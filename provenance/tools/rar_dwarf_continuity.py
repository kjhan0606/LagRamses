"""Check one-fluid checkpoint membership and compare matched particle drifts."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from rar_dwarf_checkpoint import validate

root = Path(sys.argv[1])
last = int(sys.argv[2])
assert last in (2,3)
n = 512**3
sample = np.sort(np.random.default_rng(20261218).choice(n, size=2**17, replace=False))+1
selected = np.zeros(n+1, dtype=bool)
selected[sample] = True

def inspect(number):
    tag = f"{number:05d}"
    directory = root/f"output_{tag}"
    data = directory/f"data_{tag}.h5"
    assert (directory/"COMPLETE").is_file()
    meta = {k.strip():v.strip() for k,v in (line.split("=",1) for line in
        (directory/f"info_{tag}.txt").read_text().splitlines() if "=" in line)}
    item = validate(data)
    assert item["output_counter"]==number+1 and item["schedule_counter"]==1
    assert int(meta["nstep_coarse"]) == item["coarse_step"]
    np.testing.assert_allclose(float(meta["aexp"]),item["aexp"],rtol=1e-12)
    item["time"] = float(meta["time"])
    with h5py.File(data) as f:
        attrs=f["header"].attrs
        for key,expected in (("boxlen",1.),("boxlen_ini",25.),("h0",67.36)):
            np.testing.assert_allclose(np.asarray(attrs[key]).item(),expected,rtol=1.e-6)
        p=f["particles"]
        state=np.full((len(sample),6),np.nan)
        for start in range(0,n,2**20):
            sl=slice(start,start+2**20)
            assert not np.any(p["ptypep"][sl])
            ids=p["identity"][sl].astype(np.int64)
            use=selected[ids]
            where=np.searchsorted(sample,ids[use])
            for j,key in enumerate(("x_1","x_2","x_3","v_1","v_2","v_3")):
                state[where,j]=p[key][sl][use]
        assert np.isfinite(state).all()
    return item,state

a,x=inspect(last-1)
b,y=inspect(last)
assert b["coarse_step"]>a["coarse_step"] and b["aexp"]>a["aexp"]
dt=b["time"]-a["time"]
assert dt>0
def compare(z):
    raw=z[:,:3]-x[:,:3]
    shift=raw-np.rint(raw)
    estimate=dt*.5*(x[:,3:]+z[:,3:])
    err=np.linalg.norm(shift-estimate,axis=1)*512
    return dict(wraps=int(np.any(abs(raw)>.5,axis=1).sum()),
                component_correlation=float(np.corrcoef(shift.ravel(),estimate.ravel())[0,1]),
                median_drift_cells=float(np.median(np.linalg.norm(shift,axis=1))*512),
                residual_cells_p50_p90_p99=np.percentile(err,[50,90,99]).tolist())

matched=compare(y)
# Use a random permutation, not adjacent IDs which can be Lagrangian neighbours.
permuted=compare(np.random.default_rng(127).permutation(y,axis=0))
assert matched["residual_cells_p50_p90_p99"][0]<permuted["residual_cells_p50_p90_p99"][0]
print(json.dumps(dict(previous=a,current=b,sampled=len(sample),matched=matched,
                      permuted=permuted),indent=2,allow_nan=False))
