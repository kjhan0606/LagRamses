"""Test the angular momentum balance of a fixed comoving window in gas zooms."""
import json
from pathlib import Path
import sys

import numpy as np

from peak_gas_impulse import DX, physical_weights, read, test

RADII = (16, 32, 40)
norm = np.linalg.norm


def coords(n):
    assert n % 2 == 0
    return np.moveaxis(np.indices((n,)*3, dtype=float), 0, -1) - (n-1)/2


def window(x, radius):
    # Positions in cells. The taper and its first two derivatives vanish at R.
    assert radius + 2 <= len(x)//2
    u = np.maximum(1 - (x*x).sum(axis=-1)/radius**2, 0)
    return u**3, -6*u[..., None]**2*x/radius**2


def crossmean(x, y, w):
    return w.ravel() @ np.cross(x, y).reshape(-1, 3)


def moment(rho, v, g, p, x, radius):
    w, grad = window(x, radius)
    mass = np.sum(rho*w)
    prob = rho*w/mass
    def centre(a):
        return a - prob.ravel() @ a.reshape(-1, 3)
    r, u = centre(x), centre(v)
    j = crossmean(r, u, prob)
    # Centre the acceleration to suppress cancellation from bulk acceleration.
    gravity = crossmean(r, centre(g), prob)
    # A fixed window sees the absolute velocity, including the bulk flow.
    crossing = rho * (grad*v).sum(axis=-1)/mass
    adv = crossmean(r, u, crossing) - j*crossing.sum()
    pressure = crossmean(r, grad, (p - p.mean())/mass)
    return dict(j=j, gravity=gravity, adv=adv, pressure=pressure)


def derivative(a, axis, order):
    # No weight reaches a wrapped stencil.
    d = (np.roll(a, -1, axis)-np.roll(a, 1, axis))/2
    if order == 2:
        return d
    assert order == 4
    return (4*d - (np.roll(a, -2, axis)-np.roll(a, 2, axis))/4)/3


def rhs(rho, v, p, order):
    # Independent pointwise Euler fluxes. These are not the Riemann fluxes.
    m = rho[..., None]*v
    drho = -sum(derivative(m[..., k], k, order) for k in range(3))
    dm = -sum(derivative(m*v[..., k, None], k, order) for k in range(3))
    dp = -np.stack([derivative(p, k, order) for k in range(3)], axis=-1)
    return drho, dm, dp


def discrete(rho, v, x, radius, flux):
    drho, dm, dp = flux
    w, _ = window(x, radius)
    w /= (rho*w).sum()
    weights = (w*rho).ravel()
    r = x - weights @ x.reshape(-1, 3)
    bulk = weights @ v.reshape(-1, 3)
    j = crossmean(r, v-bulk, rho*w)
    # Differentiate the normalized, centred moment including dM and d(r_cm).
    adv = crossmean(r, dm-drho[..., None]*bulk, w) - j*np.sum(w*drho)
    return adv, crossmean(r, dp, w)


def check():
    tests = test()
    x = coords(20)
    xx, yy, zz = np.moveaxis(x, -1, 0)
    one = np.ones_like(xx)
    rot = np.stack((-yy, xx, 0*zz), axis=-1)
    m = moment(one, rot, rot + [4, -2, 1], one, x, 7)
    w, _ = window(x, 7)
    target = [0, 0, np.sum(w*(xx**2+yy**2))/w.sum()]
    for k in ("j", "gravity"):
        np.testing.assert_allclose(m[k], target, atol=1e-12)
    for k in ("adv", "pressure"):
        np.testing.assert_allclose(m[k], 0, atol=1e-12)
    # Translating uniform gas through a smooth velocity shear, with a
    # quadratic cross term, gives a nonzero advective spin derivative.
    v = np.stack((one, xx**2, 0*zz), axis=-1)
    a = moment(one, v, rot, one, x, 7)
    d = discrete(one, v, x, 7, rhs(one, v, one, 4))
    np.testing.assert_allclose(d[0], -np.array(target), atol=1e-11)
    np.testing.assert_allclose(a["adv"], -np.array(target), atol=.01, rtol=.005)
    rng = np.random.default_rng(197)
    rho = one + .03*xx
    p = 1 + .02*yy
    v = rng.normal(size=x.shape)+[3, -1, .5]
    for order in (2, 4):
        flux = rhs(rho, v, p, order)
        drho, dm, dp = flux
        adv, pressure = discrete(rho, v, x, 7, flux)
        # Direct derivative using the perturbed mass and momentum.
        def perturbed(t):
            density = rho + t*drho
            vel = (rho[..., None]*v + t*(dm+dp))/density[..., None]
            return moment(density, vel, rot, p, x, 7)["j"]
        h = 1.e-5
        np.testing.assert_allclose((perturbed(h)-perturbed(-h))/(2*h), adv+pressure, atol=2.e-9)
        assert pressure[2] > 0
    tests.update(angular_derivative=True, shear=True, rotation_torque=True)
    return tests


def analyse(state):
    rho, velocity, force, p = state
    v, g = [np.moveaxis(z, 0, -1) for z in (velocity, force)]
    x = coords(len(rho))
    rows = {r: moment(rho, v, g, p, x, r) for r in RADII}
    for order in (2, 4):
        flux = rhs(rho, v, p, order)
        for r, row in rows.items():
            row[f"adv{order}"], row[f"pressure{order}"] = discrete(rho, v, x, r, flux)
    return rows


def integrate(first, last, a, b):
    dt = b["time"] - a["time"]
    assert a["omega"] == b["omega"] and dt > 0
    check_dt, weights = physical_weights(a["a"], b["a"], a["omega"])
    np.testing.assert_allclose(check_dt, dt, atol=0, rtol=5.e-4)
    weights *= dt/check_dt
    unit = b["dx_kpc"]*b["vunit_ms"]/1000
    np.testing.assert_allclose(a["dx_kpc"]*a["vunit_ms"]/1000, unit, rtol=1.e-12)
    # x is in cells. In code time d(x_cells)/dt = v / DX.
    terms = dict(start=unit*first["j"], end=unit*last["j"],
                 change=unit*(last["j"]-first["j"]))
    terms["gravity"] = .5*dt*unit*(first["gravity"]+last["gravity"])
    terms["g_alt"] = unit*(weights[0]*first["gravity"]+weights[1]*last["gravity"])
    for key in ("adv", "pressure", "adv2", "pressure2", "adv4", "pressure4"):
        terms[key] = .5*dt*unit/DX*(first[key]+last[key])
    return terms


def describe(t):
    np.testing.assert_allclose(t["start"]+t["change"], t["end"], rtol=1.e-12, atol=1.e-18)
    for suffix in ("", "2", "4"):
        t["residual"+suffix] = t["change"]-t["gravity"]-t["adv"+suffix]-t["pressure"+suffix]
    t["residual_alt"] = t["residual"] + t["gravity"]-t["g_alt"]
    length = norm(t["change"])
    assert length > 0
    return dict(vectors=t, norms={k:norm(v) for k,v in t.items()},
                projections={k:np.dot(t[k], t["change"])/length**2
                             for k in ("gravity","adv","pressure","residual")})


def main(site, models):
    assert __debug__ and (site, models) in (("l_PP", "qnl"), ("q_PP", "qn"), ("q_PP", "qnl"))
    meta = json.loads(Path("site.json").read_text())
    assert site == meta["site"]
    centre = ((np.array(meta["original_xyz"])+meta["shift_xyz"])%256)*64 + 32
    np.testing.assert_array_equal(centre, np.array(meta["shifted_box"])*16384)
    report = dict(site=site, centre=centre.tolist(), units="kpc km/s", tests=check(), inputs={}, rows={})
    prior = json.loads(Path("previous.json").read_text()) if site == "l_PP" else None
    fields = {}
    for model in models:
        state, a = read(model+"0", centre, 0, primitives=True)
        first = analyse(state)
        state, b = read(model+"1", centre, 1, primitives=True)
        last = analyse(state)
        del state
        if model != "l":
            np.testing.assert_allclose(b["time"]-a["time"], 152*.0425, rtol=1.e-10)
        report["inputs"][model] = [a, b]
        fields[model] = {r:integrate(first[r], last[r], a, b) for r in RADII}
        if prior:
            for r in (16, 32):
                ref = prior["endpoint"]["apertures"][f"taper_{r}"][model]["mass"]
                np.testing.assert_allclose(fields[model][r]["start"], ref, rtol=1e-7, atol=5e-16)
    for a, b in ("qn","ql","nl"):
        if b in models:
            fields[a+"-"+b] = {r:{k:val-fields[b][r][k] for k,val in fields[a][r].items()}
                               for r in RADII}
    print("model R start end change gravity transport pressure residual central2_res central4_res alt_g_res")
    for model, rows in fields.items():
        report["rows"][model] = by_r = {}
        for radius, terms in rows.items():
            by_r[radius] = entry = describe(terms)
            names = ("start", "end", "change", "gravity", "adv", "pressure", "residual",
                     "residual2", "residual4", "residual_alt")
            print(model, radius, *(f"{entry['norms'][k]:.6g}" for k in names))
    Path("summary.json").write_text(json.dumps(report, indent=2, allow_nan=False,
                                               default=lambda x:x.tolist())+"\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
