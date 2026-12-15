"""Check physical BH mass, accepted accretion, and thermal energy before cooling."""
import json
from pathlib import Path
import re
import sys
import numpy as np
from check_qumond_cosmo_step import records

root = Path(sys.argv[1])
h0 = float(np.float32(67.36))
mass = float(np.float32(.0493017))*1.88e-29*(h0/100)**2*(16*3.08e24)**3
close = np.testing.assert_allclose


def stellar(text, gross, heat, steps, ev):
    from check_qumond_cosmo_stellar import exchanges, birth_chemistry
    births = records(text,"RAR_STELLAR_BIRTH_V1",13)
    commits = records(text,"RAR_STELLAR_COMMIT_V1",28,True)
    elements = records(text,"RAR_STELLAR_ELEMENT_V1",9,True)
    # The first Bondi receipt for a leaf records its post-SSP state
    # before gas removal. No new sinks or hydro transport intervene.
    precision = {}
    for row in ev:
        key = (row[0],1,row[1],row[2])
        if key not in precision:
            precision[key] = np.spacing(abs(row[11:29])*row[6])
    result = exchanges(commits,elements,receiver_ulp=precision)
    result["max_element_discrepancy_code"] = float(max(abs(elements[:,8]-elements[:,9])))
    inv = {}
    for label in ("before_native_return","after_native_return","before_native_birth","after_native_birth"):
        rows = records(text,"RAR_GLOBAL_INVENTORY_V1"+label,33)
        np.testing.assert_array_equal(rows[:,0],np.arange(steps))
        if np.any(rows[:,[22,23,29,30,31]]) or np.any(rows[:,32]!=1):
            raise ValueError("Invalid particle inventory")
        close(rows[:,27],rows[:,28],atol=1e-19,rtol=1e-10)
        inv[label] = rows[:,3:]
    _,chem = birth_chemistry(text,births,inv)
    first = inv["before_native_return"][0]
    end = inv["after_native_birth"]
    total = end[:,0]+end[:,22]+end[:,25]+.1*gross.cumsum()
    # GRAFIC stores Omega_m in binary32. The namelist Omega_b is binary64.
    gas_ic = .0493017/float(np.float32(.0493017))
    close(first[0],gas_ic,atol=1e-12,rtol=0)
    close(total,gas_ic+1e-8,atol=1e-12,rtol=0)
    close(end[-1,22],chem["birth_mass_code"]-result["stellar_debit_code"],rtol=1e-10,atol=1e-15)
    positive = commits[commits[:,11]>0]
    # Compare primordial thermal energy after subtracting advected kinetic
    # energy from each gas increment. Later enriched SSP commits are separate.
    pop = records(text,"RAR_POPIII_V1",12,True)
    by_key = {tuple(c[:6]):c for c in commits}
    thermal = np.zeros(steps)
    seen = set()
    for row in pop:
        key = tuple(row[:6])
        if key in seen:
            raise ValueError("Duplicate primordial receipt")
        seen.add(key)
        c = by_key[key]
        if row[9]==0:
            close(c[11:16],0,atol=0,rtol=0)
            continue
        if c[11]<=0 or row[7]<.0027 or row[10]<=0:
            raise ValueError("Invalid primordial return")
        energy = (c[15]-np.dot(c[12:15],c[12:15])/(2*c[11]))*c[10]
        close([c[11]*c[8],energy],row[9:11],atol=0,rtol=1.e-7)
        thermal[int(row[0])] += energy
    result["primordial_heat_erg"] = thermal.tolist()
    overlap = sorted(set(np.flatnonzero(thermal>0).tolist()) & set(np.flatnonzero(heat>0).tolist()))
    if np.any(heat>0) and not overlap:
        raise ValueError("No concurrent stellar and AGN energy release")
    result.update(births=len(births),positive_returns=len(positive),overlap_steps=overlap,
                  birth_mass_code=chem["birth_mass_code"],final_stars_code=end[-1,22],
                  max_mass_error_code=float(max(abs(total-(gas_ic+1e-8)))),
                  max_birth_debit_error=chem["max_abs_birth_debit_error_code"])
    return result


def audit(mode):
    nml = (root/mode/"effective.nml").read_text()
    steps = int(re.search(r"nstepmax=(\d+)",nml).group(1))
    if steps not in (2,8):
        raise ValueError("Unknown seed fixture")
    text = (root/mode/"run.log").read_text()
    clock = records(text,"RAR_QUMOND_SSP_CLOCK_V1",6)
    dt = records(text,"RAR_QUMOND_EVOLVE_END_V1",5)
    for rows in clock,dt:
        np.testing.assert_array_equal(rows[:,0],np.arange(steps))
    if np.any(clock[:,5]<=0) or np.any(clock[:,3]<=(.4 if steps==8 else .8)):
        raise ValueError("Invalid expansion or proper time")
    src = records(text,"RAR_NATIVE_SINK_SOURCE_V1",7)
    if len(src)<3 or np.any(src[:,2]!=1):
        raise ValueError("Missing unique sink")
    close(src[:,4],src[:,5],rtol=1e-12,atol=0)
    ev = records(text,"RAR_NATIVE_SINK_ACCRETION_V1",50)
    if not len(ev) or np.any(ev[:,3]!=1) or np.any(ev[:,4]!=18) or np.any(ev[:,7]<0):
        raise ValueError("Missing or invalid donor events")
    close(ev[:,8],.9*ev[:,7],rtol=1e-12,atol=0)
    close(ev[:,10],.1*ev[:,7]*mass*2.99792458e10**2,rtol=1e-10,atol=0)
    # A single rounded subtraction can lose up to half a density ULP.
    if np.any(ev[:,11]<=0) or np.any(ev[:,29]<=0):
        raise ValueError("Invalid gas density")
    close(ev[:,6],2.**(-3*ev[:,1]),atol=0,rtol=1e-13)
    residual = abs((ev[:,11]-ev[:,29])*ev[:,6]-ev[:,7])
    ulp = np.spacing(ev[:,11])*ev[:,6]
    if np.any(residual > .5*ulp + 4*np.spacing(ev[:,7])):
        raise ValueError("Donor debit outside rounding bound",max(residual/ulp))
    close(ev[:,29:46],ev[:,11:28]*(ev[:,29:30]/ev[:,11:12]),rtol=1e-12,atol=5e-15)
    compact = re.sub(r"RAR_NATIVE_SINK_INVENTORY_V1\s*","RAR_NATIVE_SINK_INVENTORY_V1",text)

    def inventory(label):
        rows = records(compact,"RAR_NATIVE_SINK_INVENTORY_V1"+label,13)
        np.testing.assert_array_equal(rows[:,0],np.arange(steps))
        close(rows[:,2],1,rtol=0,atol=0)
        close(rows[:,1],dt[:,2],rtol=1e-13,atol=1e-15)
        return rows

    pre,post = inventory("before_feedback"),inventory("after_feedback")
    before,after = inventory("before_accretion"),inventory("after_accretion")
    gross = np.array([ev[ev[:,0]==k,7].sum() for k in range(steps)])
    if gross[0]<=0:
        raise ValueError("No first-step mass transfer")
    close(before[:,3]-after[:,3],gross,rtol=1e-7,atol=1e-14)
    close(after[:,8],1e-8+.9*gross.cumsum(),rtol=1e-11,atol=1e-20)
    close(np.delete(pre,7,1),np.delete(post,7,1),rtol=0,atol=0)
    heat = post[:,7]-pre[:,7]
    parts = compact.split("RAR_NATIVE_SINK_INVENTORY_V1before_feedback")[1:]
    for delta,part in zip(heat,parts):
        deposits = records(part.split("RAR_NATIVE_SINK_INVENTORY_V1after_feedback")[0],"RAR_AGN_COMMIT_V1",27)
        close(delta,deposits[:,13].sum(),atol=1e-18,rtol=1e-8)
    erg = heat*mass*(16*1e5*h0/clock[:,3])**2
    if mode=="on":
        if erg[0]<=0:
            raise ValueError("No first-step gas heating")
        close(erg,.15*.1*.9*gross*mass*3e10**2,rtol=1e-6,atol=0)
    elif np.any(heat) or "RAR_AGN_COMMIT_V1" in text:
        raise ValueError("Disabled AGN deposited energy")
    out = dict(max_donor_ulp=float(max(residual/ulp)),scale_factor=clock[:,3].tolist(),gross_code=gross.tolist(),final_bh_code=post[-1,8],
               deposited_erg=erg.tolist(),radiated_erg=(.1*gross*mass*2.99792458e10**2).tolist(),
               max_deposit_mass_error=float(max(abs(src[:,4]-src[:,5]))),
               endpoint_time_bias=(dt[:,3]*clock[:,3]**2/(clock[:,2]-clock[:,1])-1).tolist())
    if steps==8:
        out["stellar"]=stellar(text,gross,heat,steps,ev)
    if "ic_refmap_fixed=.false." in nml:
        from qumond_seed_remap import audit_remap
        out["remap"]=audit_remap(root/mode,text,dt[:,2],clock[:,3])
        if root.name=="qumond_seed_limited_1753629":
            limited=records(text,"RAR_QUMOND_CHILD_LIMIT_V1",4)
            if not len(limited) or not np.all((limited[:,3]>=0)&(limited[:,3]<1)):
                raise ValueError("Missing or invalid Euler limiter")
            for change in out["remap"]:
                step=change["step"]
                rows=limited[limited[:,0]==step]
                if len(rows)>change["created"]:
                    raise ValueError("More limited octets than new grids")
                change["theta"]=rows[:,3].tolist()
                path=root/mode/f"gas_regrid_{step:05d}_after.tsv"
                u=np.loadtxt(path)[:,4:]
                if np.any(u[:,0]<=0) or not np.isfinite(u).all():
                    raise ValueError("Invalid density or state")
                internal=u[:,4]-.5*(u[:,1:4]**2).sum(1)/u[:,0]
                if min(internal)<=0:
                    raise ValueError("Nonpositive energy after refinement")
                change["min_internal"]=float(min(internal))
            if sum(len(x["theta"]) for x in out["remap"])!=len(limited):
                raise ValueError("Unmatched limiter application")
    return pre[0], ev[ev[:,0]==0], out


off,e0,a = audit("off")
on,e1,b = audit("on")
np.testing.assert_array_equal(off,on)
np.testing.assert_array_equal(e0,e1)
print(json.dumps(dict(off=a,on=b),indent=2,allow_nan=False))
