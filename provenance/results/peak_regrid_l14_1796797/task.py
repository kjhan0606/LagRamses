"""Compare the two solvers at matched post-refinement endpoints."""
import json
from pathlib import Path
import re
import numpy as np

def records(log, key, n):
    arr = np.array([chunk.split()[:n] for chunk in log.split(key)[1:]],float)
    assert arr.ndim == 2 and arr.shape[1] == n and np.isfinite(arr).all()
    return arr

log = Path("rank_0.log").read_text()
ref = Path("reference.log").read_text()
assert "Run completed" in log and "FFTW3 CPU direct Poisson solver enabled" in log
assert "HDF5: streaming restore with saved Hilbert ownership" in log
steps = np.arange(160,184)
end = records(log,"RAR_QUMOND_EVOLVE_END_V1",5)
np.testing.assert_array_equal(end[:,0],steps)
np.testing.assert_allclose(end,records(ref,"RAR_QUMOND_EVOLVE_END_V1",5)[:len(end)],atol=1.e-11,rtol=1.e-10)
np.testing.assert_allclose(end[:,3],.0425,rtol=0,atol=1.e-12)
inv = records(re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", log),
              "RAR_GLOBAL_INVENTORY_V1after_native_birth",34)
np.testing.assert_array_equal(inv[:,0],steps)
assert not inv[:,23:].any() and (inv[:,2]==19).all() and (inv[:,7]>0).all()
np.testing.assert_allclose(inv[:,3],inv[0,3],rtol=1.e-8,atol=0.)
pub = records(log,"RAR_QUMOND_PUBLICATION_V1",10)
old = records(ref,"RAR_QUMOND_PUBLICATION_V1",10)
old = old[old[:,0]<184]
np.testing.assert_array_equal(pub[:,[0,2]],old[:,[0,2]])
np.testing.assert_allclose(pub[:,[1,9]],old[:,[1,9]],atol=1.e-15,rtol=1.e-7)
assert pub[:,5:7].max()<=1.e-9 and pub[:,7].max()<=1.e-12
mesh = records(log,"RAR_QUMOND_MPI_REGRID_V1",4)
test = records(log,"RAR_QUMOND_REGRID_SHADOW_V1",14)
np.testing.assert_array_equal(mesh[:,0],[182,183])
np.testing.assert_array_equal(test[:,0],mesh[:,0])
assert test[:,5:9].max()<=1.e-9 and test[:,9].max()<=1.e-12
assert test[:,10].max()<=1.e-6 and (test[:,11:]>=0).all()
rows = []
for row,change in zip(test,mesh,strict=True):
    stage = pub[(pub[:,0]==row[0]) & (pub[:,2]==change[3])][0]
    np.testing.assert_array_equal(row[1:3],stage[3:5])
    np.testing.assert_allclose(row[5:7],stage[5:7],rtol=1.e-10,atol=0.)
    rows.append(dict(step=int(row[0]),leaves=int(change[3]),cold_iters=row[1:3].tolist(),
                     warm_iters=row[3:5].tolist(),cold_residual=row[5:7].tolist(),warm_residual=row[7:9].tolist(),
                     balance=row[9],relative_force_l2=row[10],setup_seconds=row[11],
                     cold_seconds=row[12],warm_seconds=row[13]))
print(json.dumps(dict(steps=len(end),end_a=inv[-1,1],before_and_after=rows,
    iterations_ratio=test[:,3:5].sum()/test[:,1:3].sum(),
    seconds_ratio=(test[:,11]+test[:,13]).sum()/test[:,12].sum()),indent=2))
