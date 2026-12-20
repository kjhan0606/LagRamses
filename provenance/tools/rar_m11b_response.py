"""Perturb radial gas masses in m11b at two fixed baryonic accelerations."""
import csv
import sys

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import linprog

sys.path.insert(0, ".")
from native import A0, G, SI, assign, check, field_at, frame, phantom, poisson, unit, write
from stencil import force_on_slab


def transpose_ring(radius):
    """Transpose the radial projection, trilinear sampling and fourth-order force."""
    grid = (n-1)/2 + rays*radius/dx
    base = np.floor(grid).astype(int)
    frac = grid-base
    out = np.zeros((n, n, n))
    for b in np.ndindex(2, 2, 2):
        w = np.where(b, frac, 1-frac).prod(axis=1)
        for j in range(3):
            coef = -w*rays[:, j]/(12*dx*len(rays))
            for step, mult in ((-1, 8.), (1, -8.), (-2, -1.), (2, 1.)):
                loc = base+b
                loc[:, j] += step
                np.add.at(out, tuple(loc.T), mult*coef)
    return out


def pullback(phi, h):
    """h + D4 . [J(g_N) D2 P h] with positive centred derivatives D2,D4."""
    psi = poisson(h, dx)
    yz = np.arange(-4, n+4) % n
    for j in range(0, n, 8):
        ii = np.arange(j-4, j+12) % n
        tile = phi[np.ix_(ii, yz, yz)]
        g = [force_on_slab(tile, k, dx=dx) for k in range(3)]
        u = psi[np.ix_(ii, yz, yz)]
        grad = []
        for k in range(3):
            left = [slice(2, -2)]*3
            right = left.copy()
            left[k], right[k] = slice(1, -3), slice(3, -1)
            grad.append((u[tuple(right)] - u[tuple(left)])/(2*dx))
        norm2 = sum(v*v for v in g)
        mag = np.sqrt(norm2)
        assert mag.min() > 1.e-30*A0
        root = np.sqrt(1 + 4*A0/mag)
        # F(g) = (nu - 1) g. The radial eigenvalue has an extra y nu'(y).
        radial = -(A0/(mag*root)) * sum(t*v for t, v in zip(grad, g))/norm2
        for k in range(3):
            flux = .5*(root-1)*grad[k] + radial*g[k]
            h[j:j+8] -= force_on_slab(flux, k, dx=dx)
    return h


def annuli(h):
    # The smoothed Poisson solve is symmetric. Trilinear sampling transposes CIC.
    back = poisson(h, dx, .25)
    w = map_coordinates(back, (n-1)/2 + gas[:, :3].T/dx, order=1, mode="grid-wrap")
    return np.bincount(group, weights=w*gas[:, 3]*(4*np.pi*G/dx**3), minlength=10)


def inward(phi):
    v = field_at(phi, dx, points).reshape(2, len(rays), 3)
    return -(v*rays).sum(axis=2).mean(axis=1)


def ratio(v):
    assert np.all(v > 0.)
    return np.log10(v[1]/v[0])


def evaluate(tag, change, grad=None):
    particles = gas.copy()
    particles[:, 3] *= 1 + change[group]
    bar = poisson(assign([particles, stars], n, dx), dx, .25)
    g = field_at(bar, dx, points).reshape(2, len(rays), 3)
    radial = -(g*rays).sum(axis=2)
    b = radial.mean(axis=1)
    vec = (.5*(1 + np.sqrt(1 + 4*A0/np.linalg.norm(g, axis=2)))*radial).mean(axis=1)
    q = b + inward(poisson(phantom(bar, dx), dx))
    if tag == "base":
        np.testing.assert_allclose(b*SI, float(ref["matched_g"]), rtol=1e-9, atol=0)
        np.testing.assert_allclose(q*SI, [float(ref[k]) for k in ("inner_Q", "outer_Q")],
                                   rtol=1e-9, atol=0)
    else:
        np.testing.assert_allclose(b, b0 + db @ change, rtol=1.e-10, atol=0)
        if tag.startswith("fixed"):
            np.testing.assert_allclose(b, b0, rtol=1.e-10, atol=0)
            np.testing.assert_allclose(particles[:, 3].sum(), gas[:, 3].sum(), rtol=1.e-11)
    rows.append(dict(grid=case, run=tag, inner=r[0], outer=r[1],
                     mass=particles[:, 3].sum(), half_L1=.5*(mass @ abs(change)),
                     b1=b[0]*SI, b2=b[1]*SI, Q1=q[0]*SI, Q2=q[1]*SI,
                     baryon_dex=ratio(b), local_vector_dex=ratio(vec), full_dex=ratio(q),
                     linear_dex=ratio(q) if grad is None else ratio(q0)+grad @ change))
    print(tag, rows[-1], flush=True)
    return bar if tag == "base" else None, b, q


check()
case = sys.argv[1]
n, box = {"fine": (512, 64.), "wide": (384, 96.)}[case]
dx = box/n
with open("roots.csv") as f:
    ref, = (row for row in csv.DictReader(f) if row["config"] == case and
            row["mode"] == "disc" and row["angles"] == "2048")
r = np.array([float(ref[k]) for k in ("a", "b")])
with np.load("m11b_native.npz", allow_pickle=False) as src:
    normal = frame(src["gas"], 10.)
    gas, stars = (src[k][:, :4].astype(float) for k in ("gas", "star"))
e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal, e1)
t = np.arange(2048)*2*np.pi/2048
rays = np.cos(t[:, None])*e1 + np.sin(t[:, None])*e2
points = (r[:, None, None]*rays).reshape(-1, 3)
edges = np.array([0., 4., 6., 7., 8., 9., 10., 11., 12., 14., 20.])
radius = np.hypot(gas[:, :3]@e1, gas[:, :3]@e2)
assert radius.max() <= 20.
group = np.searchsorted(edges[1:-1], radius, side="right")
mass = np.bincount(group, weights=gas[:, 3])
assert mass.shape == (10,) and min(mass) > 0
rows = []
phi, b0, q0 = evaluate("base", np.zeros(10))
db = np.array([annuli(transpose_ring(a)) for a in r])
h = transpose_ring(r[1])/q0[1] - transpose_ring(r[0])/q0[0]
gradient = annuli(pullback(phi, h))/np.log(10.)
del phi, h
eq = np.vstack([mass/mass.sum(), db/b0[:, None]])
assert np.linalg.matrix_rank(eq) == 3 and np.linalg.norm(gradient) > 0
fit = linprog(-gradient/np.linalg.norm(gradient), A_eq=eq, b_eq=np.zeros(3),
              bounds=(-.2, .2), method="highs")
assert fit.success, fit.message
opt = fit.x
assert np.max(abs(eq @ opt)) < 1.e-11 and np.max(abs(opt)) <= .2000001
write("annuli", [dict(grid=case, start=a, end=b, gas_msun=m, change=x, dB1=u*SI,
                      dB2=v*SI, dQ_dex=d, dex_contribution=d*x)
                 for a, b, m, x, u, v, d in zip(edges[:-1], edges[1:], mass, opt,
                                                 *db, gradient, strict=True)])
checks = []
for tag, direction in (("free", np.random.default_rng(117225).uniform(-1, 1, 10)),
                       ("fixed", opt)):
    step = 1.e-4
    vals = [ratio(evaluate(tag+suffix, s*step*direction, gradient)[2])
            for s, suffix in ((1, "_h"), (-1, "_minus_h"))]
    finite = (vals[0]-vals[1])/(2*step)
    predicted = direction @ gradient
    checks.append(dict(grid=case, test=tag, finite=finite, adjoint=predicted, error=finite-predicted))
    np.testing.assert_allclose(finite, predicted, atol=2.e-8, rtol=2.e-6)
for sign in (-1, 1):
    evaluate("fixed_minus" if sign < 0 else "fixed_plus", opt*sign, gradient)
write("profiles", rows)
write("checks", checks)
print("GAS_RESPONSE_VERIFIED")
