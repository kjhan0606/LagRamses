"""Compare an evolving remapped L14 trajectory against the original cold restart."""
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
steps = np.arange(160,192)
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
old = old[old[:,0]<192]
np.testing.assert_array_equal(pub[:,[0,2]],old[:,[0,2]])
np.testing.assert_allclose(pub[:,[1,9]],old[:,[1,9]],atol=1.e-15,rtol=1.e-7)
assert pub[:,5:7].max()<=1.e-9 and pub[:,7].max()<=1.e-12
mesh = records(log,"RAR_QUMOND_MPI_REGRID_V1",4)
cold_mesh = records(ref,"RAR_QUMOND_MPI_REGRID_V1",4)
np.testing.assert_array_equal(mesh[:,0],np.arange(182,192))
np.testing.assert_array_equal(mesh[:,[0,2,3]],cold_mesh[:,[0,2,3]])
np.testing.assert_allclose(mesh[:,1],cold_mesh[:,1],atol=1.e-11,rtol=0.)
guess = records(log,"RAR_QUMOND_REGRID_GUESS_V1",2)
np.testing.assert_allclose(guess,mesh[:,:2],atol=1.e-11,rtol=0.)
assert "RAR_QUMOND_REGRID_SHADOW_V1" not in log
assert "RAR_QUMOND_REGRID_GUESS_V1" not in ref

# The inventories contain 19 volume integrals, the leaf count and
# 11 particle/sink counters. The reference is a closed prefix of 1789313.
cold = records(re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", ref),
               "RAR_GLOBAL_INVENTORY_V1after_native_birth",34)
np.testing.assert_array_equal(inv[:,[0,2,22]],cold[:,[0,2,22]])
np.testing.assert_allclose(inv[:,1],cold[:,1],rtol=1.e-12,atol=0.)
assert not cold[:,23:].any()
np.testing.assert_allclose(inv[:,3],cold[:,3],rtol=1.e-10,atol=0.)
np.testing.assert_allclose(inv[:,4:22],cold[:,4:22],rtol=1.e-7,atol=1.e-20)
np.testing.assert_allclose(inv[:,7],cold[:,7],rtol=1.e-7,atol=0.)

def work(series):
    # Use the first publication on the changed mesh, before the zero-work repeat.
    return np.array([series[(series[:,0]==step)&(series[:,2]==leaves)][0,3:5]
                     for step,_,_,leaves in mesh],dtype=int)

def relative(i):
    return float(np.max(np.abs(inv[:,i]/cold[:,i]-1)))

print(json.dumps(dict(steps=len(end),end_a=inv[-1,1],regrids=mesh[:,0].astype(int).tolist(),
    cold_iterations=work(old).tolist(),warm_iterations=work(pub).tolist(),
    post_regrid_ratio=float(work(pub).sum()/work(old).sum()),
    all_iterations_ratio=float(pub[:,3:5].sum()/old[:,3:5].sum()),
    max_relative_gas_mass=relative(3),max_relative_gas_energy=relative(7),
    max_absolute_gas_momentum=float(np.max(np.abs(inv[:,4:7]-cold[:,4:7]))),
    max_residual=float(pub[:,5:7].max()),max_balance=float(pub[:,7].max())),indent=2))
