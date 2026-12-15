"""Compare zero-force shear endpoints with the inviscid advected solution."""
from pathlib import Path
import json
import sys
import numpy as np

from paired_mesh_audit import entropy_change
from paired_shear_ic import velocity, METHODS, MODE, SHAPES, STEPS
from paired_sonic import ledger, entropy, write_table
from paired_step_inventory import verify


def check_force(log, base, steps):
    factor = 8**(base-4)
    marks = [tuple(map(int,line.split()[1:])) for line in log.splitlines()
             if line.startswith("RAR_SHEAR_ZERO ")]
    expected = [(s,lev,n*factor) for s in range(steps+1)
                for lev,n in ((base,4096),(base+1,512))]
    if marks != expected:
        raise ValueError("Missing zero acceleration check")
    for s,lev,count in marks:
        flagged = 64*factor if lev==base else 0
        tag = (f"[RAR_AMR_MAP] source=ic_refmap_preserved level={lev} "
               f"step={s} active={count} flagged={flagged}")
        if log.count(tag+"\n")!=1:
            raise ValueError("Missing refinement check")
    if log.count("IC/namelist omega_b consistent:")!=2:
        raise ValueError("Missing omega_b")


def masks(level, key, base):
    m = 2**base
    j = (key[:,None]//[1,m,m*m])%m
    lo,hi = 3*m//8,5*m//8
    adjacent = (level==base)&(((j>=lo)&(j<hi)).sum(1)==2)&(
        (j==lo-1)|(j==hi)).any(1)
    if adjacent.sum()!=6*(m//4)**2:
        raise ValueError("Wrong face count")
    return {"coarse_other":(level==base)&~adjacent,
            "coarse_face":adjacent,"fine":level==base+1}


def exact(x, shape, dt, unit):
    return velocity(x-SHAPES[shape][0]*dt/unit,shape).T


def measure(cells, shape, base, dt):
    def ordered(step):
        a = cells[cells[:,0]==step]
        return a[np.lexsort((a[:,2],a[:,1]))]
    a,b = ordered(0),ordered(STEPS)
    np.testing.assert_array_equal(a[:,1:3],b[:,1:3])
    level,key = a[:,1:3].astype(int).T
    m = 2**level
    x = (key%m+.5)/m
    vol = m.astype(float)**-3
    n = 2**base
    unit = float(np.float32(67.36))*float(np.float32(25/.6736/n))*n/float(np.float32(.02))
    rho0 = float(np.float32(.0493017))/float(np.float32(.315))
    v0,v1 = [unit*r[:,5:]/r[:,3,None] for r in (a,b)]
    np.testing.assert_allclose(a[:,3],rho0,atol=0.,rtol=2.e-12)
    np.testing.assert_allclose(v0,exact(x,shape,0.,unit).astype("f4"),atol=1.e-7,rtol=2.e-7)
    ref = exact(x,shape,dt,unit)
    dev2 = ((v1-ref)**2).sum(axis=1)
    mass = vol*b[:,3]
    s0,s1 = vol@a[:,4],vol@b[:,4]
    def kinetic(r):
        return .5*np.sum(vol[:,None]*r[:,5:]**2/r[:,3,None],axis=0)
    k0,k1 = kinetic(a),kinetic(b)
    drift = (k1.sum()-k0.sum()+s1-s0)/(s0+k0.sum())
    if abs(drift)>1.e-10:
        raise ValueError("Endpoint energy drift")
    stat = dict(velocity_unit_kms=unit,initial_U=s0,initial_kinetic=k0.sum(),
                initial_transverse=k0[1:].sum(),delta_U=s1-s0,
                delta_kinetic=k1.sum()-k0.sum(),energy_drift=drift,
                l2_velocity_error_kms=np.sqrt(mass@dev2/mass.sum()),
                max_density_error=np.max(abs(b[:,3]/rho0-1)))
    amp = SHAPES[shape][1]
    if amp:
        coeff = mass@((v1[:,1]+1j*v1[:,2])*(ref[:,1]-1j*ref[:,2]))/mass.sum()/amp**2
        stat.update(heating_over_shear=(s1-s0)/k0[1:].sum(),
                    transverse_loss=1-k1[1:].sum()/k0[1:].sum(),
                    mode_ratio=abs(coeff),phase_error_rad=np.angle(coeff))
    else:
        stat.update(heating_over_shear=None,transverse_loss=None,mode_ratio=None,phase_error_rad=None)
    parts = []
    for zone,cut in masks(level,key,base).items():
        share = vol[cut]
        parts.append(dict(zone=zone,cells=int(cut.sum()),volume=share.sum(),
                          delta_U_over_initial=share@(b[cut,4]-a[cut,4])/s0,
                          regional_U_ratio=(share@b[cut,4])/(share@a[cut,4]),
                          max_density_error=max(abs(b[cut,3]/rho0-1)),
                          velocity_error_kms=np.sqrt(mass[cut]@dev2[cut]/mass[cut].sum())))
    np.testing.assert_allclose(sum(r["delta_U_over_initial"] for r in parts),(s1-s0)/s0,
                               rtol=1.e-10,atol=1.e-12)
    return stat,parts


def run(root):
    results,rows,zones = {},[],[]
    clocks = None
    for line in (root/"cases.txt").read_text().splitlines()[1:]:
        name,lev,shape,method,solver,slope = line.split()
        base = int(lev)
        if (name!=f"{method}{2**base}_{shape}" or name in results or
                METHODS[method]!=(solver,int(slope)) or shape not in SHAPES):
            raise ValueError("Unexpected case")
        folder = root/name
        print(name,flush=True)
        p = folder/"run"
        log = (p/"run.log").read_text()
        if (folder/"status.txt").read_text().strip()!=name+" DONE" or any(
                list(p.glob(g)) for g in ("output_*","backup_*","*.h5")):
            raise ValueError("Launcher status or dump")
        check_force(log,base,STEPS)
        hist = verify(log,folder,"shear",steps=STEPS,base=base)
        stat,entry = ledger(log,STEPS,slope=="9",base=base)
        raw = np.fromfile(p/"gas_base.bin","<f8").reshape(STEPS+1,4105)
        if (not np.isfinite(raw).all() or np.any(raw[:,4:]<=0) or
                np.any(np.diff(raw[:,1:4],axis=0)<=0)):
            raise ValueError("Invalid gas history")
        if clocks is None:
            clocks = raw[:,:4].copy()
        np.testing.assert_array_equal(raw[:,:4],clocks)
        np.testing.assert_array_equal(raw[:,0],np.arange(STEPS+1))
        starts = hist["records"][::2]
        np.testing.assert_allclose(raw[:,1],[r["a"] for r in starts],atol=5.e-16,rtol=0)
        np.testing.assert_allclose(entry[:,:,:5].sum(1),[r["gas"] for r in starts],rtol=2.e-11,atol=2.e-18)
        np.testing.assert_allclose(raw[:,9:].mean(1),hist["reference"][0],atol=0.,rtol=2.e-12)
        cells = np.fromfile(p/"entropy.bin","<f8").reshape(-1,8)
        stat.update(entropy(cells[:,:5],STEPS,entry,base=base),**entropy_change(cells[:,:5],STEPS))
        values,parts = measure(cells,shape,base,raw[-1,2]-raw[0,2])
        np.testing.assert_allclose(stat["final_to_initial_thermal"],1+values["delta_U"]/values["initial_U"],
                                   rtol=3.e-12,atol=0)
        stat.update(values,final_z=1/raw[-1,1]-1,code_time=raw[-1,2]-raw[0,2],
                    initial_T_mu=raw[0,6]*raw[0,8],min_T_mu=np.min(raw[:,6]*raw[:,8]))
        results[name] = stat
        rows.append(dict(case=name,**{k:stat[k] for k in (
            "final_to_initial_thermal","delta_mass_weighted_lnK","heating_over_shear","transverse_loss",
            "l2_velocity_error_kms","max_density_error","mode_ratio","phase_error_rad","energy_drift",
            "volume_fraction_K_outside_10pct","limited_fraction","initial_T_mu","min_T_mu","final_z")}))
        zones.extend(dict(case=name,**part) for part in parts)
    if len(results)!=2*len(METHODS)*len(SHAPES):
        raise ValueError("Incomplete shear suite")
    write_table("heating.csv",rows)
    write_table("regions.csv",zones)
    Path("audit.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]))
