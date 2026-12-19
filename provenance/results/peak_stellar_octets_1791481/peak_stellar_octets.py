"""Measure an upper bound on endpoint stellar densities per grid from all stars."""
import csv
import json
from pathlib import Path

import h5py
import numpy as np


def moments(x, v, m, level, scale_nh):
    n = 2**(level-1)
    ix = np.floor((x%1)*n).astype(int)
    keys = np.ravel_multi_index(ix.T,(n,n,n))
    groups = []
    for index in np.unique(keys):
        use = keys==index
        w = m[use]
        dv = v[use]-np.average(v[use],weights=w,axis=0)
        sigma = np.sqrt(np.average(dv**2,weights=w,axis=0))
        nh = w.sum()*n**3*scale_nh
        groups.append(dict(index=int(index),count=int(use.sum()),mass=w.sum(),nh=nh,
                           max_sigma_kms=sigma.max(),both=bool(nh>.1 and sigma.max()>20.)))
    np.testing.assert_allclose(sum(r["mass"] for r in groups),m.sum(),rtol=1e-13,atol=0)
    assert sum(r["count"] for r in groups)==len(m)
    return groups


def measure(job, mode, birth):
    root = Path(f"/gpfs/kjhan/RAR_QUMOND/runs/peak_birth_release_{job}")
    report = json.loads((root/"summary.json").read_text())[mode]
    assert report["sinks"][-1]==0
    with h5py.File(root/mode/"output_00001/data_00001.h5") as f:
        attrs = f["header"].attrs
        assert attrs["qumond_birth_level"].item()==birth and attrs["nstep_coarse"].item()==160
        a,box,h0,om = [attrs[k].item() for k in ("aexp","boxlen_ini","h0","omega_m")]
        nh = om*1.88e-29*(h0/100)**2/a**3*.76/1.66e-24
        p = f["particles"]
        m = p["mass"][:]
        assert len(m)==report["stars"][-1] and (m>0).all() and (p["identity"][:]>0).all()
        np.testing.assert_allclose(m.sum(),report["star_mass"],rtol=1e-12)
        pos,vel = [np.column_stack([p[f"{name}_{j}"][:] for j in (1,2,3)]) for name in ("x","v")]
        assert np.isfinite(pos).all() and np.isfinite(vel).all()
        vel *= 100*box/a
    rows = []
    summary = {}
    for level in range(birth,report["finest"]+1):
        groups = moments(pos, vel, m, level, nh)
        rows.extend(dict(job=job,mode=mode,level=level,**g) for g in groups)
        summary[level] = dict(occupied=len(groups),stars=len(m),max_count=max(g["count"] for g in groups),
                              max_nh=max(g["nh"] for g in groups),max_sigma_kms=max(g["max_sigma_kms"] for g in groups),
                              dense=sum(1 for g in groups if g["nh"]>.1),both=sum(g["both"] for g in groups))
    return rows, summary


# A strict velocity tie fails. The first two stars share a periodic position.
sample = moments(np.array([[0.,0.,0.],[1.,0.,0.],[.5,.5,.5]]),
                 np.array([[0.,0.,0.],[40.,0.,0.],[39.,0.,0.]]),np.ones(3),3,1.)
assert len(sample)==2 and sample[0]["max_sigma_kms"]==20 and not any(s["both"] for s in sample)
out, counts = [], {}
for job, mode, floor in [(1791451,"held",6),(1791451,"early",6),(1791360,"early",7)]:
    rows, counts[f"{floor}_{mode}"] = measure(job,mode,floor)
    out.extend(rows)
assert counts["6_early"][7]==counts["7_early"][7]
with open("octets.csv","x") as stream:
    writer = csv.DictWriter(stream,fieldnames=list(out[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(out)
print(json.dumps(counts,indent=2,allow_nan=False))
