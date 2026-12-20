"""Find equal-acceleration locations directly from the 3D mesh, before looking up QUMOND."""
import csv
import sys

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, ".")
from native import G, SI, assign, check, field_at, frame, phantom, poisson, unit, write


def read(filename):
    with open(filename) as f:
        return list(csv.DictReader(f))


def make_sphere():
    rows = read(config+"_shells.csv")
    boundaries = np.array([float(t["end"]) for t in rows])
    mass = np.array([float(t["fitted"]) for t in rows])
    assert mass.min() >= 0
    np.testing.assert_allclose(mass.sum(), total_mass, rtol=1.e-9)
    counts = np.array([int(t["count"]) for t in rows])
    value = np.r_[mass/counts*(4*np.pi*G/dx**3), 0.]
    rhs = np.empty((n, n, n))
    x2 = ((np.arange(n)-(n-1)/2)*dx)**2
    yz = x2[:, None] + x2[None, :]
    for j in range(n):
        rhs[j] = value[np.searchsorted(boundaries**2, yz + x2[j])]
    np.testing.assert_allclose(rhs.sum()*dx**3/(4*np.pi*G), total_mass, rtol=1.e-9)
    return poisson(rhs, dx, .25)


def mean(phi, r, unit_vectors):
    return -(field_at(phi, dx, r*unit_vectors)*unit_vectors).sum(axis=1).mean()


def find_roots(phi, rays):
    # 10.25 kpc is the outermost centre in the original velocity comparison.
    # Test the inner branch around the minimum in the baryonic field.
    b = 10.25
    target = mean(phi, b, rays)
    def resid(r):
        return mean(phi, r, rays)/target-1.
    grid = np.linspace(7.75, 9., 101)
    values = [resid(x) for x in grid]
    intervals = [(x,y) for x,y,p,q in zip(grid[:-1],grid[1:],values[:-1],values[1:],strict=True)
                 if p*q < 0 or p == 0]
    assert len(intervals) == 1, (config, intervals)
    a = brentq(resid,*intervals[0],xtol=1.e-11)
    mismatch = abs(resid(a))
    assert mismatch < 1.e-10
    return a, b, target*SI, mismatch


def test(mode):
    print(config, mode, flush=True)
    bar = make_sphere() if mode == "sphere" else poisson(assign(pieces, n, dx), dx, .25)
    angles, solutions = {}, {}
    for num, offset in [(256,0.), (512,.5), (2048,0.)]:
        theta = (np.arange(num)+offset)*2*np.pi/num
        angles[num] = np.cos(theta[:,None])*e1 + np.sin(theta[:,None])*e2
        solutions[num] = find_roots(bar, angles[num])
    q = bar + poisson(phantom(bar, dx), dx)
    orig = [r for r in read(config+"_curves.csv") if float(r["fraction"]) == float(mode=="disc")]
    for row in orig:
        for field, phi in [("bar",bar),("Q",q)]:
            value = mean(phi, float(row["radius"]), angles[256])*SI
            np.testing.assert_allclose(value, float(row[field]), rtol=1.e-9, atol=1.e-24)
    for num, (a,b,g,err) in solutions.items():
        x,y = [mean(q,r,angles[num])*SI for r in (a,b)]
        d = np.log10(y/x)
        rows.append(dict(config=config, mode=mode, angles=num, a=a, b=b, separation=b-a,
                         reaches_two_kpc=int(b-a>=2.), matched_g=g, mismatch=err,
                         inner_Q=x, outer_Q=y, log_ratio=d, percent=100*(y/x-1)))
        if num == 2048:
            print(mode, a, b, g, d, 100*(y/x-1), flush=True)


check()
rows = []
with np.load("m11b_native.npz") as src, np.load("shell.npz") as shell:
    normal = frame(src["gas"], 10.)
    e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    e2 = np.cross(normal, e1)
    for config,n,box,cut in (("wide",384,96,20),("fine",512,64,20),("outer",512,128,50)):
        dx = box/n
        pieces = []
        for species in ("gas","star"):
            pieces.append(src[species][:,:4])
            if cut > 20:
                z = shell[species]
                pieces.append(z[np.linalg.norm(z[:,:3],axis=1)<=cut])
        total_mass = sum(z[:,3].sum() for z in pieces)
        for model in ("sphere","disc"):
            test(model)
write("roots",rows)
print("FIRE_ROOTS_VERIFIED")
