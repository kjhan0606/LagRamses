"""Measure actual changes of gas mass in the fixed Group 434 volume."""
import json
import sys
from pathlib import Path
import numpy as np
from g434_matched_thermal import N, refmap
from g434_matched_velocity import snapshot_gas_moments

mask,reg=refmap(Path("mask"))
mask=mask.astype(bool)
assert mask.sum()==15116 and N==256
coords=np.argwhere(mask)
offsets=np.indices((8,)*3).reshape(3,-1).T*32
def regions(m):
    core=m.copy()
    extended=m.copy()
    for axis in range(3):
        for sign in (-1,1):
            adjacent=np.roll(m,sign,axis)
            core &= adjacent
            extended |= adjacent
    return dict(mask=m,interior=core,inner_skin=m&~core,outer_skin=extended&~m,extended=extended)

def inflow(moment):
    f=np.zeros_like(moment[0])
    for axis,p in enumerate(moment[1:]):
        f+=.5*N*(np.roll(p,1,axis)-np.roll(p,-1,axis))
    assert abs(f.sum())<1.e-12*np.abs(f).sum()
    # Independent sum over exterior faces of the registered region.
    inward=0.
    for axis,p in enumerate(moment[1:]):
        for sign in (-1,1):
            faces=mask&~np.roll(mask,-sign,axis)
            inward-=sign*N/2*(p[faces]+np.roll(p,-sign,axis)[faces]).sum()
    np.testing.assert_allclose(inward,f[mask].sum(),atol=1e-16,rtol=1e-10)
    return f

def load(root,number):
    meta=json.loads((root/"summary.json").read_text())
    assert meta["stars"]==meta["sinks"]==0
    data,h=snapshot_gas_moments(root/f"output_{number:05d}/data_{number:05d}.h5")
    np.testing.assert_allclose(data[0].sum(),meta["gas_mass"],rtol=1e-10)
    np.testing.assert_allclose(h["aexp"],meta["final_scale_factor"],rtol=1e-11,atol=0)
    # Peculiar km/s to d(x/L)/d(supercomoving code time).
    data[1:]*=h["aexp"]/(100*h["box_mpc_h"])
    return meta,h,data[0].copy(),inflow(data)

a,ha,m0,f0=load(Path(sys.argv[1]),4)
b,hb,m1,f1=load(Path(sys.argv[2]),5)
for key in ("omega_b","omega_m","h0","box_mpc_h"):
    assert ha[key]==hb[key]
assert b["initial_time"]==a["final_time"] and b["initial_scale_factor"]==a["final_scale_factor"]
assert a["final_coarse_step"]+b["completed_steps"]==b["final_coarse_step"]
dt=b["final_time"]-a["final_time"]
np.testing.assert_allclose(dt,.085*123,atol=1e-10,rtol=0)
np.testing.assert_allclose(m0.sum(),m1.sum(),rtol=1e-11)
change=m1-m0
estimate=(f0+f1)*(.5*dt)
def metrics(ix):
    start,end=m0[ix],m1[ix]
    diff=change[ix]
    approx=estimate[ix]
    return dict(cells=start.size,start_mass=start.sum(),end_mass=end.sum(),
        initial_contrast=start.mean()/m0.mean()-1,final_contrast=end.mean()/m1.mean()-1,
        fractional_change=diff.sum()/start.sum(),gaining_cells=int((diff>0).sum()),
        gaining_mass_fraction=start[diff>0].sum()/start.sum(),
        flux_estimate=approx.sum()/start.sum(),flux_relative_l2=np.linalg.norm(approx-diff)/np.linalg.norm(diff),
        flux_correlation=np.corrcoef(diff,approx)[0,1])
report=dict(start=ha,end=hb,dt=dt,regions={k:metrics(v) for k,v in regions(mask).items()})
r=report['regions']
for k in ('start_mass','end_mass'):
    np.testing.assert_allclose(r['mask'][k],r['interior'][k]+r['inner_skin'][k],rtol=1e-12)
    np.testing.assert_allclose(r['extended'][k],r['mask'][k]+r['outer_skin'][k],rtol=1e-12)
rows=[]
for shift in offsets:
    ix=tuple(((coords+shift)%N).T)
    rows.append([*shift,mask[ix].sum(),m0[ix].sum(),m1[ix].sum(),change[ix].sum()/m0[ix].sum()])
table=np.array(rows)
assert np.isfinite(table).all()
np.testing.assert_allclose(table[0,-1],r["mask"]["fractional_change"],rtol=1e-12)
for name,select in (("translated",np.arange(512)>0),("disjoint_from_mask",table[:,3]==0)):
    v=table[select,-1]
    report[name]=dict(count=len(v),lower=int((v<table[0,-1]).sum()),positive=int((v>0).sum()),
        quantiles=np.quantile(v,[.05,.5,.95]).tolist())
np.savetxt("offsets.tsv",table,delimiter="\t",header="dx dy dz overlap start_mass end_mass fraction")
print(json.dumps(report,indent=2,allow_nan=False))
