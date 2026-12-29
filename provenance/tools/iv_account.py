"""Track work along the simulated path and compare ring moments to the final dump."""
import csv
import json
from pathlib import Path
import numpy as np
from iv_live import R, DX, S, BOX_KPC, RING_WIDTH, UNIT_L, UNIT_V, UNIT_T, MYR, N, read_grafic
from iv_budget import budget


def audit(gas, layer, calls):
    lines = Path("run.log").read_text().splitlines()
    def parse(prefix, n):
        a = np.array([s.split()[1:] for s in lines if s.strip().startswith(prefix+" ")],float)
        assert a.ndim==2 and a.shape[1]==n and np.isfinite(a).all()
        return a
    idx, myr, field = calls
    snapshots = parse("IV_GAS",6)
    work = parse("IV_WORK",6)
    rings = parse("IV_RING",7).reshape(len(idx),7,7)
    for a in (snapshots,work):
        np.testing.assert_array_equal(a[:,0],idx)
        np.testing.assert_allclose(a[:,1]*UNIT_T/MYR,myr,rtol=1.e-12)
    np.testing.assert_array_equal(rings[:,:,0],np.repeat(idx[:,None],7,axis=1))
    np.testing.assert_array_equal(rings[:,:,1],np.tile(np.arange(1,8),(len(idx),1)))
    mass,energy,kinetic,lz = snapshots[:,2:].T
    power,torque,transport,spread = work[:,2:].T
    assert mass.min()>0 and kinetic.min()>0 and (energy-kinetic).min()>0
    assert transport[0]==spread[0]==0 and lz[0]>0
    np.testing.assert_allclose(mass,mass[0],rtol=1.e-9)
    rho,vx,vy,vz,p = [read_grafic(Path("ic/ic_"+s),N) for s in "duvwp"]
    start = [rho,rho*vx,rho*vy,rho*vz,1.5*p+0.5*rho*(vx**2+vy**2+vz**2)]
    for i,fields in ((0,start),(-1,gas)):
        b = budget(np.asarray(fields))
        np.testing.assert_allclose(snapshots[i,2:],[b[k] for k in ("mass","gas","kinetic","Lz")],
                                   atol=1.e-15,rtol=5.e-9)
    weights = rings[:,:,2]
    assert np.min(weights)>0
    vr,vp,vz = np.moveaxis(rings[:,:,3:6]/weights[:,:,None]*UNIT_V,-1,0)
    acc = rings[:,:,6]/weights*UNIT_L/UNIT_T**2/100.
    for i,epoch in ((0,"initial"),(-1,"final")):
        with open(epoch+".csv") as f:
            rows = list(csv.DictReader(f))
        for v,k in ((vr,"mean_vr_kms"),(vp,"vphi_kms"),(vz,"mean_vz_kms")):
            np.testing.assert_allclose(v[i],[float(r[k]) for r in rows],rtol=1.e-9,atol=1.e-8)
        src = rho if i==0 else gas[0]
        np.testing.assert_allclose(weights[i],[src[abs(S*BOX_KPC-r)<RING_WIDTH/2].sum()*DX**3 for r in R],rtol=1.e-9)
    # The log pairs the gas just before synchronisation with the new field.
    # The snapshot also contains this gas but stores the preceding force.
    np.testing.assert_allclose(acc[-1],[r["total_layer"] for r in layer],rtol=1.e-8,atol=1.e-19)
    def integral(v):
        return np.r_[0.,np.cumsum(.5*(v[:-1]+v[1:])*np.diff(myr)*MYR/UNIT_T)]
    E0 = energy[0]
    dE = (energy-E0)/E0
    dL = (lz-lz[0])/lz[0]
    flow = integral(power)/E0
    adv = np.cumsum(transport)/E0
    err = np.cumsum(abs(spread))/E0
    torque_integral = integral(torque)/lz[0]
    cols = dict(step=idx,time_myr=myr,external_a0=field,mass_code=mass,energy_code=energy,kinetic_code=kinetic,
                Lz_code=lz,dE_E0=dE,work_momentum_E0=flow,work_density_E0=adv,
                density_quadrature_spread_E0=err,residual_momentum_E0=dE-flow,residual_density_E0=dE-adv,
                dL_L0=dL,torque_integral_L0=torque_integral,residual_L0=dL-torque_integral)
    np.savetxt("work.csv",np.column_stack(list(cols.values())),header=",".join(cols),delimiter=",",comments="")
    with open("rings.csv","x",newline="") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(["step","time_myr","external_a0","radius_kpc","gas_mass_code","vr_kms","vphi_kms","vz_kms","inward_ms2"])
        for i in range(len(idx)):
            for k,r in enumerate(R):
                out.writerow([i,myr[i],field[i],r,weights[i,k],vr[i,k],vp[i,k],vz[i,k],acc[i,k]])
    facts = {k:float(v[-1]) for k,v in cols.items()}
    facts["max_relative_mass_change"] = float(np.max(abs(mass/mass[0]-1)))
    Path("work.json").write_text(json.dumps(facts,indent=2,allow_nan=False)+"\n")
