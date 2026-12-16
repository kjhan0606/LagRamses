"""Gas growth on matched scale factors in the adiabatic 16^3/32^3 fixture."""
from pathlib import Path
import csv
import json
import re
import sys
import numpy as np

from paired_first_step import log_check
from paired_step_inventory import reference, verify
from paired_response import elapsed_myr, HUBBLE_MYR

TARGETS = (48.75, 48.5, 48.)
BRANCHES = ("lcdm","newtonian","qumond")
BANDS = ((0,7),(0,3),(3,5),(5,7))


def at(a, data, target):
    if not np.all(np.diff(a)>0) or not a[0]<target<=a[-1]:
        raise ValueError("Missing bracket or nonmonotone expansion")
    j = int(np.searchsorted(a,target))
    w = (target-a[j-1])/(a[j]-a[j-1])
    return (1.-w)*data[j-1]+w*data[j],j,float(w)


def modes(cube):
    # Input xyz. No deconvolution. Use both signs away from Nyquist.
    if cube.shape!=(16,)*3 or not np.isfinite(cube).all():
        raise ValueError("Invalid base field")
    f = np.fft.fftn(cube,norm="forward")
    np.testing.assert_allclose(np.sum(abs(f)**2),np.mean(cube**2),rtol=2.e-13,atol=0.)
    k2 = np.sum(np.array(np.meshgrid(*([np.fft.fftfreq(16)*16]*3),indexing="ij"))**2,axis=0)
    return {f"{lo}_{hi}":f[(k2>lo**2)&(k2<=hi**2)] for lo,hi in BANDS}


def norm(f):
    return float(np.linalg.norm(f))


def projection(f, seed):
    return float(np.vdot(seed,f).real/np.vdot(seed,seed).real)


def diagnostic(log, a, time, branch, dt, *, base=4):
    n = len(a)-1
    log_check(log,branch,steps=n,base=base)
    if "*** DIAG" in log:
        raise ValueError("Hydro diagnostic failed")
    if branch=="lcdm":
        if log.count("FFT direct solve DONE")<n:
            raise ValueError("Missing native gravity passes")
        return dict(fft_count=log.count("FFT direct solve DONE"))
    np.testing.assert_allclose(np.diff(time),float(dt),atol=1.e-12,rtol=0)
    if log.count("RAR_QUMOND_EVOLVE_END_V1")!=n:
        raise ValueError("Missing gas step")
    pubs = np.array([line.split()[:10] for line in log.split("RAR_QUMOND_PUBLICATION_V1")[1:]],float)
    if pubs.shape!=(n+1,10) or not np.isfinite(pubs).all():
        raise ValueError("Missing composite fields")
    np.testing.assert_array_equal(pubs[:,0],np.r_[0,np.arange(n)])
    np.testing.assert_allclose(pubs[:,1],time,atol=1.e-11,rtol=0)
    if (np.any(pubs[:,2]!=4544*8**(base-4)) or np.any(abs(pubs[:,5:7])>1.e-9)
            or np.any(abs(pubs[:,7])>1.e-12) or np.any(pubs[:,9]<=0)):
        raise ValueError("Composite solver accuracy")
    factor = float(np.float32(25/.6736))*float(np.float32(67.36))**2*1.e8/(3.08e24*a**3)
    return dict(worst_residual=float(np.max(abs(pubs[:,5:7]))),
                initial_final_accel_ms2=(pubs[:,9]*factor)[[0,-1]].tolist())


def restrict_initial(ic, base):
    """Average leaf densities onto the common 16^3 output grid."""
    if base not in (4,5,6,7):
        raise ValueError("Unsupported AMR pair")
    m = 2**base
    n = m//4
    active = slice(3*m//8,5*m//8)
    sub = slice(3*m//4,5*m//4)
    initial = ic[base].copy()
    fine = ic[base+1][sub,sub,sub]
    initial[active,active,active] = fine.reshape(n,2,n,2,n,2).mean(axis=(1,3,5))
    r = m//16
    return initial.reshape(16,r,16,r,16,r).mean(axis=(1,3,5))


def initial_mass_crosscheck(cells,base,reported):
    """Replay the original ordered reduction and independently sum the same leaves."""
    from math import fsum
    initial=cells[cells[:,0]==0]
    count=8**(base-4)
    if (len(initial)!=4544*count or np.any(initial[:4032*count,1]!=base)
            or np.any(initial[4032*count:,1]!=base+1)
            or not np.isfinite(initial).all() or np.any(initial[:,3]<=0)):
        raise ValueError("Invalid initial mass records")
    weights=np.ldexp(initial[:,3],-3*initial[:,1].astype(int))
    ordered=np.cumsum(weights,dtype=np.float64)[-1]
    # The inventory prints 15 significant decimal digits.
    np.testing.assert_allclose(ordered,reported,rtol=6.e-15,atol=0.)
    exact=fsum(weights)
    nu=(len(weights)-1)*2.**-53
    if abs(ordered-exact)>exact*nu/(1.-nu):
        raise ValueError("Ordered gas sum exceeds binary64 summation bound")
    return exact,ordered


def load(folder,branch,n,dt,*,base=4,targets=None):
    run=folder/"run"
    if any(list(run.glob(p)) for p in ("output_*","backup_*","*.h5")):
        raise ValueError("Unexpected dump")
    raw=np.fromfile(run/"gas_base.bin",dtype="<f8").reshape(n+1,4105)
    if not np.isfinite(raw).all() or np.any(raw[:,4:]<=0):
        raise ValueError("Nonfinite or nonpositive state")
    np.testing.assert_array_equal(raw[:,0],np.arange(n+1))
    a,time,proper=raw[:,1:4].T
    if np.any(np.diff(raw[:,1:4],axis=0)<=0):
        raise ValueError("Nonmonotone clock")
    log=(run/"run.log").read_text()
    state=diagnostic(log,a,time,branch,dt,base=base)
    ledger=verify(log,folder,branch,steps=n,base=base)
    expected=ledger["reference"][0]
    begins=ledger["records"][::2]
    np.testing.assert_allclose(a,[r["a"] for r in begins],atol=5.e-16,rtol=0.)
    rho=raw[:,9:].reshape(n+1,16,16,16).transpose(0,3,2,1)
    masses=rho.mean(axis=(1,2,3))
    logged=np.array([r["gas"][0] for r in begins])
    if base in (6,7):
        # The independent leaf record at initialization permits a compensated
        # sum without changing the comparison tolerance or any later entry.
        leaves=np.fromfile(run/"entropy.bin",dtype="<f8").reshape(-1,5)
        precise,ordered=initial_mass_crosscheck(leaves,base,logged[0])
        state.update(initial_ordered_mass=ordered,initial_compensated_mass=precise,
                     initial_logged_mass=logged[0],initial_restricted_mass=masses[0])
        logged[0]=precise
    np.testing.assert_allclose(masses,logged,atol=2.e-13,rtol=0.)
    np.testing.assert_allclose(masses,expected,atol=0.,rtol=2.e-12)
    ic={}
    reference(folder,branch,leaf_density=ic,base=base)
    initial=restrict_initial(ic,base)
    np.testing.assert_allclose(rho[0],initial,rtol=2.e-12,atol=0.)
    delta=rho/masses[:,None,None,None]-1.
    t2=raw[:,6:8]*raw[:,8:9]
    state.update(steps=n,a_end=a[-1],min_density=raw[:,4].min(),max_density=raw[:,5].max(),
                 initial_min_T_over_mu=t2[0,0],min_T_over_mu=t2[:,0].min(),max_T_over_mu=t2[:,1].max(),
                 max_abs_mass_drift=float(np.max(abs(masses/expected-1))),
                 max_abs_global_gas_momentum=float(np.max(abs(np.array([v["gas"][1:4] for v in begins])))),
                 max_ancestor_visits=max(v["ancestor_visits"] for v in begins),
                 max_retired_null_tails=max(v["retired_null_tails"] for v in begins),
                 steps_with_retired_null_tails=sum(v["retired_null_tails"]>0 for v in begins))
    omega=.315 if branch=="lcdm" else .0493017
    values={49.:modes(delta[0])}
    state["epochs"]={}
    for z in (TARGETS if targets is None else targets):
        target=1/(1+z)
        field,j,w=at(a,delta,target)
        values[z]=modes(field)
        tau=at(a,proper,target)[0]
        elapsed=elapsed_myr(a[0],target,*map(float,np.float32([omega,1-omega])))
        state["epochs"][z]=dict(left=j-1,right=j,weight=w,frw_myr=elapsed,
                                 runtime_myr=(tau-proper[0])*HUBBLE_MYR)
    return state,a,values

def score(fields):
    result=[]
    for method,keys in (("default",BRANCHES),("half",("half","newtonian_half","qumond_half")),
                        ("flat",tuple(br+"_flat" for br in BRANCHES))):
        for z in (49.,*TARGETS):
            for band in fields["lcdm"][z]:
                start=[fields[k][49.][band] for k in keys]
                now=[fields[k][z][band] for k in keys]
                l,b,q=now
                np.testing.assert_array_equal(start[1],start[2])
                for branch,first in zip(BRANCHES,start):
                    np.testing.assert_array_equal(first,fields[branch][49.][band])
                base=dict(method=method,z=z,band=band,count=len(q))
                for name,first,f in zip(BRANCHES,start,now):
                    base[name+"_rms"]=norm(f)
                    base[name+"_growth"]=norm(f)/norm(first)
                    base[name+"_projection"]=projection(f,first)
                    base[name+"_delta_rms"]=norm(f-first)
                reference=fields["qumond_half"][z][band]-fields["newtonian_half"][z][band]
                base.update(Q_minus_N_rms=norm(q-b),Q_minus_N_seed_projection=projection(q-b,start[1]),
                            Q_over_LCDM_baryons=norm(q)/norm(l),
                            Q_L_cosine=float(np.vdot(l,q).real/norm(l)/norm(q)),
                            relative_QN_change_vs_half=norm(q-b-reference)/norm(reference) if z!=49. else None)
                result.append(base)
    return result


def summarize(parent,matched):
    states,fields,clocks,failures={},{},{},{}
    for root,excluded in ((parent,{"lcdm","half"}),(matched,{"lcdm_multidim"})):
        status={line.split()[0]:line.split()[1] for line in (root/"status.txt").read_text().splitlines()}
        for row in (root/"cases.txt").read_text().splitlines()[1:]:
            name,branch,n,dt=row.split()
            folder=root/name
            print("Checking",root.name,name,flush=True)
            if name in excluded:
                log=(folder/"run/run.log").read_text()
                bad=re.search(r"\*\*\* DIAG.*?eint_min=\s*(\S+)",log)
                if status[name]!="REVIEW" or "nonpositive thermal energy" not in log or bad is None:
                    raise ValueError("Unexpected outcome of the extended LCDM tests")
                nvalid=(folder/"run/gas_base.bin").stat().st_size//(4105*8)
                failures[root.name+"/"+name]=dict(valid_records=nvalid,first_negative=float(bad.group(1)))
                continue
            if status[name]!="DONE" or name in states:
                raise ValueError("Unverified or duplicate case")
            states[name],clocks[name],fields[name]=load(folder,branch,int(n),dt)
            if name in ("lcdm","half"):
                sample=(folder/"run/gas_base.bin").read_bytes()
                if not (parent/name/"run/gas_base.bin").read_bytes().startswith(sample):
                    raise ValueError("Truncating the horizon changed the trajectory")
                states[name]["identical_to_original_prefix"]=True
    for suffix in ("","_half","_flat"):
        np.testing.assert_array_equal(clocks["qumond"+suffix],clocks["newtonian"+suffix])
    scores=score(fields)
    with Path("growth.csv").open("x") as f:
        out=csv.DictWriter(f,fieldnames=scores[0])
        out.writeheader()
        out.writerows(scores)
    with Path("audit.json").open("x") as f:
        json.dump(dict(accepted=states,excluded=failures),f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    summarize(*map(Path,sys.argv[1:]))
