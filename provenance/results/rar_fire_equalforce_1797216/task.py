"""QUMOND with the same Newtonian radial field and baryon mass, but different 3D shapes."""
import csv
import sys

import numpy as np
from scipy.optimize import LinearConstraint, minimize

sys.path.insert(0, ".")
from native import A0, G, SI, assign, check, field_at, frame, phantom, poisson, unit, write


def read(filename):
    with open(filename) as f:
        return list(csv.DictReader(f))


def radial(phi, r):
    points = (r[:, None, None]*rays).reshape(-1, 3)
    g = field_at(phi, dx, points).reshape(len(r), len(rays), 3)
    return -(g*rays).sum(axis=2).mean(axis=1)


def backproject(r):
    """Transpose of radial() for a single ring, including trilinear sampling."""
    grid = (n-1)/2 + rays*(r/dx)
    base = np.floor(grid).astype(int)
    frac = grid-base
    weights = np.zeros((n, n, n))
    for b in np.ndindex(2, 2, 2):
        part = np.where(np.array(b), frac, 1-frac).prod(axis=1)
        for j in range(3):
            coef = -part*rays[:, j]/(12*dx*len(rays))
            for shift, mult in ((-1, 8.), (1, -8.), (-2, -1.), (2, 1.)):
                loc = base+b
                loc[:, j] += shift
                np.add.at(weights, tuple(loc.T), mult*coef)
    return weights


def shell_map(edges):
    # Assign a common source density to cells with the same radial bin.
    x2 = ((np.arange(n)-(n-1)/2)*dx)**2
    yz = x2[:, None]+x2[None, :]
    labels = np.empty((n,n,n), np.uint8)
    for i in range(n):
        labels[i] = np.searchsorted(edges**2, x2[i]+yz)
    counts = np.bincount(labels.ravel())
    assert len(counts) == len(edges)+1 and counts.min() > 0
    return labels, counts[:-1]


def response(r):
    # Poisson inversion with Gaussian mass filtering is self-adjoint.
    src = backproject(r)
    trial = np.sum(src*disc)
    np.testing.assert_allclose(trial, radial(disc, np.array([r]))[0], rtol=1.e-10)
    kernel = poisson(src, dx, .25)
    signal = np.bincount(labels.ravel(), weights=kernel.ravel())[:-1]
    return signal/counts * (4*np.pi*G/dx**3)


def spherical_control():
    # A non-negative shell model constrained only by baryon mass and the
    # Newtonian field at preselected radii. No QUMOND output enters this fit.
    guess = edges[:-1]**2 * radial(disc, edges[:-1])/G
    guess += (4*np.pi/3)*edges[:-1]**3 * total_mass/box**3
    seed = np.diff(np.r_[0., guess, total_mass])
    assert seed.min() > 0, seed
    target = radial(disc, anchors)
    matrix = np.stack([response(r) for r in anchors])
    constraints = np.vstack([matrix/target[:, None], np.ones(len(seed))/total_mass])*seed
    rhs = np.ones(len(anchors)+1)
    # Minimum squared fractional shell adjustment with exact equalities.
    solution = np.ones_like(seed) + np.linalg.lstsq(
        constraints, rhs-constraints@np.ones_like(seed), rcond=None)[0]
    if solution.min() < 0:
        result = minimize(lambda x: .5*np.sum((x-1)**2), np.ones_like(seed), jac=lambda x: x-1,
                          bounds=[(0., None)]*len(seed), method="SLSQP",
                          constraints=LinearConstraint(constraints, rhs, rhs),
                          options={"ftol":1.e-12, "maxiter":500})
        assert result.success, result.message
        solution = result.x
    np.testing.assert_allclose(constraints@solution, rhs, rtol=0, atol=1.e-9)
    mass = solution*seed
    assert mass.min() >= 0
    np.testing.assert_allclose(mass.sum(), total_mass, rtol=1.e-9)
    write("shells", [dict(end=r, count=c, initial=m, fitted=v, factor=f)
                     for r,c,m,v,f in zip(edges, counts, seed, mass, solution, strict=True)])
    source = np.r_[mass/counts*(4*np.pi*G/dx**3), 0.][labels]
    assert source.min() >= 0
    phi = poisson(source, dx, .25)
    np.testing.assert_allclose(radial(phi, anchors), target, rtol=1.e-8, atol=0)
    print("shell factor range", solution.min(), solution.max(), flush=True)
    return phi


check()
config = sys.argv[1]
n, box, cut = {"fine": (512,64,20), "wide": (384,96,20), "outer": (512,128,50)}[config]
dx = box/n
with np.load("m11b_native.npz", allow_pickle=False) as f, np.load("shell.npz", allow_pickle=False) as ext:
    normal = frame(f["gas"], 10.)
    pieces = []
    for field in ("gas","star"):
        pieces.append(f[field][:,:4])
        if cut > 20:
            z = ext[field]
            pieces.append(z[np.linalg.norm(z[:,:3], axis=1) <= cut])
total_mass = sum(t[:,3].sum() for t in pieces)
mass_ref = sum(float(t["mass"]) for t in read("masses.csv") if float(t["radius"]) == cut and t["species"] != "dm")
np.testing.assert_allclose(total_mass, mass_ref, rtol=1.e-11)
e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal, e1)
theta = np.arange(256)*(2*np.pi/256)
rays = np.cos(theta[:,None])*e1 + np.sin(theta[:,None])*e2
radii = np.arange(6., 11.501, .125)
anchors = np.arange(7.25, 10.751, .5)
edges = np.r_[np.arange(6., 11.501, .25), cut]
labels, counts = shell_map(edges)
disc = poisson(assign(pieces,n,dx), dx, .25)
print(config, "constructing spherical control", flush=True)
sphere = spherical_control()
del labels
data = []
for fraction in (0., .25, .5, .75, 1.):
    print("disc mass fraction", fraction, flush=True)
    phi = sphere*(1.-fraction) + disc*fraction
    b = radial(phi, radii)
    q = radial(phi+poisson(phantom(phi, dx), dx), radii)
    scalar = b*(.5+np.sqrt(.25 + A0/b))
    assert np.isfinite([b,q,scalar]).all() and min(b.min(),q.min()) > 0
    for j,r in enumerate(radii):
        data.append(dict(config=config, n=n, box=box, cut=cut, fraction=fraction, radius=r,
                         anchor=int(r in anchors), bar=b[j]*SI, Q=q[j]*SI, scalar=scalar[j]*SI))
    del phi
# Compare the unmodified endpoint with its independent archived run.
if config == "fine":
    archive = [r for r in read("extended.csv") if r["halo"] == "m11b" and int(r["n"]) == n]
else:
    archive = [r for r in read("forces.csv") if int(r["box"]) == box and int(r["cut"]) == cut]
lookup = {float(t["radius"]):t for t in archive}
for item in data:
    if item["fraction"] == 1.:
        for k in ("bar","Q"):
            np.testing.assert_allclose(item[k], float(lookup[item["radius"]][k]), rtol=1.e-9, atol=1.e-24)
write("curves", data)
print("FIRE_EQUALFORCE_VERIFIED")
