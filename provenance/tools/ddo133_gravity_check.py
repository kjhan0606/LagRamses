"""Independent force and mass checks for the DDO 133 high-resolution solver."""
import sys
from pathlib import Path
import numpy as np
from ddo133_gravity_refine import solve,force,poisson,box,write_csv,TASKS
from analyze_qumond_spherical_reference import periodic_poisson,fourth_order_force

n=32
rho=np.random.default_rng(133).random((n,n,n))
ref=periodic_poisson(rho,1/n)
phi=poisson(rho)
np.testing.assert_allclose(phi,ref,atol=1e-13,rtol=0)
actual=np.concatenate([force(phi,i) for i in range(0,n,8)],axis=1)
np.testing.assert_allclose(actual,fourth_order_force(ref,1/n),atol=1e-12,rtol=0)
print("Asymmetric periodic test passed",flush=True)
out=Path(sys.argv[2])
out.mkdir()
rows=[]
with np.load("provenance/results/ddo133_maps_1753106/products/p3_20.npz") as data:
    stars=data["extended"]*(TASKS[5][0]/.5)
    gas=data["robust"]
for layer in (stars,gas):
    xy=np.repeat(np.repeat(layer.T,2,axis=0),2,axis=1)/4
    np.testing.assert_array_equal(xy.reshape(512,2,512,2).sum((1,3)),layer.T)
with np.load(Path(sys.argv[1])/"ddo133_mass_1753409_5/products/planes.npz") as old:
    np.testing.assert_allclose(stars.sum(),old["extended_mass"],rtol=1.e-13)
    for n,key in ((256,"base"),(512,"fine")):
        fields=solve(stars,gas,n)
        for k,z in fields.items():
            ref=old[f"extended_robust_{key}_{k}_plane"]
            error=np.max(abs(z-ref))/np.max(abs(ref))
            if not np.isfinite(error) or error>1.e-9:
                raise ValueError((n,k,error))
            rows.append(dict(n=n,component=k,relative_peak_error=error))
            print(n,k,error,flush=True)
write_csv(out/"checks.csv",rows)
