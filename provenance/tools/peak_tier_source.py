"""Bound the size of a centred L14 region using traced parent cells."""
from pathlib import Path
from itertools import product
import json
import numpy as np
from scipy.optimize import minimize

origin = np.array([15, 226, 88])
data = np.loadtxt("origins.csv", skiprows=1, delimiter=",", dtype=int)
start, end = [((data[:, i:i+3]-origin+128)%256)-128 for i in (1,4)]
assert len(np.unique(start, axis=0)) == len(start)
np.testing.assert_array_equal((start**2).sum(1), data[:,8])
np.testing.assert_array_equal((end**2).sum(1), data[:,7])
arrivals = start[data[:,7]<=4]
outer = start[data[:,7]<=16]
central = np.array([x for x in product(range(-2,3), repeat=3) if np.dot(x,x)<=4])
cells = np.unique(np.vstack([arrivals,central]), axis=0)
assert len(central)==33 and len(arrivals)==41 and len(outer)==252
old = json.loads(Path("prior.json").read_text())["arrival"]["2"]
assert old["cells"] == len(arrivals) and old["raw"]["14"]["full"] == 7
assert old["raw"]["11"]["full"] == len(arrivals)
signs = np.array(list(product((-1,1), repeat=3)))
def corners(blocks, extra):
    return blocks[:,None,:]+signs[None,:,:]*(0.5+extra/64)

def solve(extra):
    # A positive-diagonal triangular transform T covers all corners if
    # ||T x|| <= 1. Minimizing -log det T is a convex problem.
    vertices = np.unique(corners(cells,extra).reshape(-1,3), axis=0)
    radius = np.linalg.norm(vertices, axis=1).max()
    def transform(t):
        return np.array([[t[0],t[3],t[4]],[0,t[1],t[5]],[0,0,t[2]]])
    def slack(t):
        return 1-((vertices@transform(t).T)**2).sum(1)
    def jac(t):
        x,y,z = vertices.T
        a,b,c = (vertices@transform(t).T).T
        return -2*np.column_stack((a*x,b*y,c*z,a*y,a*z,b*z))
    fit = minimize(lambda t:-np.log(t[:3]).sum(), np.r_[np.ones(3)/radius,np.zeros(3)],
                   method="SLSQP", jac=lambda t:np.r_[-1/t[:3],np.zeros(3)],
                   bounds=[(1.e-5,None)]*3+[(None,None)]*3,
                   constraints=[dict(type="ineq",fun=slack,jac=jac)],
                   options=dict(ftol=1.e-10,maxiter=500))
    assert fit.success and slack(fit.x).min()>=-1.e-7, fit.message
    T = transform(fit.x)/(1+1.e-6)
    M = T.T@T
    radii = 1/np.sqrt(np.linalg.eigvalsh(M))
    assert np.all(radii>0) and radii.prod()<=radius**3*(1+1.e-5)
    def worst(blocks,margin):
        xyz = corners(blocks,margin)
        return np.einsum("ijk,kl,ijl->ij",xyz,M,xyz).max(axis=1)
    assert (worst(cells,extra)<1).all()
    # Estimate the continuum volume before MUSIC padding or RAMSES buffers.
    factor = 4*np.pi*64**3/3
    return dict(margin_L14=extra,centred_sphere_radius=float(radius),
                sphere_volume_L14=factor*radius**3,axes_in_parent_cells=radii.tolist(),
                ellipsoid_volume_L14=factor*radii.prod(),volume_ratio=radii.prod()/radius**3,
                union_volume_L14_unpadded=int(len(cells)*64**3),
                max_corner_quadratic=float(worst(cells,extra).max()),
                r4_full_without_margin=int((worst(outer,0)<=1).sum()),
                matrix_in_box_units=(M*256**2).tolist())

np.savetxt("source.csv", (cells+origin)%256, fmt="%d", delimiter=",", header="x,y,z", comments="")
print(json.dumps(dict(centre=origin.tolist(),n_cells=len(cells),n_common=74-len(cells),
                      r2=41,r4=252,designs=[solve(m) for m in (0,12,24)]),indent=2,allow_nan=False))
