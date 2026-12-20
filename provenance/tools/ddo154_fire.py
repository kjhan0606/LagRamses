"""Measure the unscaled m11b dark force at the DDO 154 ring centres."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import ellipk, ellipe

G = 4.30091727003628e-6
ACC = 1.e18/3.0856775814913673e19  # (km/s)^2/kpc to 10^-12 m/s^2
angle = np.arange(60, 391, 30)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--halo-only-mpc", type=float, help="write the dark profile at this distance and exit")
distance = parser.parse_args().halo_only_mpc
if distance is not None and not (0. < distance < 10.):
    parser.error("expected a positive distance below 10 Mpc")
radius = angle * ((4040 if distance is None else 1000*distance)*np.pi/648000)


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def kernel(r, s, z2):
    # Mean inward acceleration divided by Gm. z2 includes Plummer smoothing.
    plus = (r+s)**2 + z2
    minus = (r-s)**2 + z2
    k2 = 4*r*s/plus
    return (ellipk(k2) + (r*r-s*s-z2)/minus*ellipe(k2))/(np.pi*r*np.sqrt(plus))


def verify():
    # Independent direct quadrature, including particles almost on the ring.
    c = np.cos(np.arange(16384)*2*np.pi/16384)
    worst = 0.
    for r in radius:
        for s in (0., r/2, r-.052, r, r+.052, 2*r, 114.):
            z2 = .052**2
            exact = kernel(r, s, z2)
            direct = np.mean((r-s*c)/((r-s)**2+2*r*s*(1-c)+z2)**1.5)
            worst = max(worst, abs(exact-direct))
    assert worst < 1.e-9
    return worst


def force(dm, axis, eps):
    x = dm[:, :3]
    z = x@axis
    s = np.linalg.norm(x-z[:, None]*axis, axis=1)
    acc = np.zeros((len(eps), len(radius)))
    for start in range(0, len(dm), 131072):
        sl = slice(start, start+131072)
        for j, e in enumerate(eps):
            z2 = z[sl]**2+e**2
            for i, r in enumerate(radius):
                acc[j, i] += G*(kernel(r, s[sl], z2)@dm[sl, 3])
    return acc


def contrasts(v):
    return v[[6, 7]]-np.sqrt(radius[[6, 7]]/radius[[3, 4]])*v[[3, 4]]


def changes(g):
    return (g[[6, 7]]-g[[3, 4]])*ACC


err = verify()
host = json.loads(Path("host.json").read_text())
assert host["run"] == "m11b_res2100" and host["particles"]["coarse"]["closest_kpc"] > 114
with np.load("m11b_native.npz", allow_pickle=False) as src, np.load("shell.npz", allow_pickle=False) as ext:
    dm, outer, gas = src["dm"], ext["dm"], src["gas"]
    star20 = src["star"][:, 3].sum()
n = len(dm)+len(outer)
assert n == host["particles"]["dm"]["n_inside"] >= 1000000
np.testing.assert_allclose(dm[:, 3].sum()+outer[:, 3].sum(), host["particles"]["dm"]["mass_inside"])
dist = np.linalg.norm(dm[:, :3], axis=1)
dout = np.linalg.norm(outer[:, :3], axis=1)
assert dist.max() <= 20 < dout.min() and dout.max() <= 114
g = gas[np.linalg.norm(gas[:, :3], axis=1) < 10.]
axis = (g[:, 3]*g[:, 7])@np.cross(g[:, :3], g[:, 4:7])
axis /= np.linalg.norm(axis)
counts = np.searchsorted(np.sort(dist), radius, side="right")
mass = np.array([dm[dist <= r, 3].sum() for r in radius])
np.testing.assert_allclose(mass, counts*dm[0, 3], rtol=1.e-8)
fields = {"sphere": G*mass/radius**2}
eps = [.052, .104, .208]
inside = force(dm, axis, eps)
full = inside+force(outer, axis, eps)
for j, e in enumerate(eps):
    fields[f"plane20_{round(e*1000)}"] = inside[j]
    fields[f"plane114_{round(e*1000)}"] = full[j]
assert np.all(np.array(list(fields.values())) > 0)
write("halo", [dict(angle=a, kpc=radius[i], count=counts[i], mass=mass[i],
                    **{key: acc[i]*ACC for key, acc in fields.items()}) for i, a in enumerate(angle)])

if distance is not None:
    print(json.dumps(dict(mpc=distance, particles=n, quadrature_max_abs=err), allow_nan=False))
    raise SystemExit(0)

data = np.genfromtxt("radial.csv", names=True, delimiter=",")
groups = sorted(set(zip(data["mesh"], data["h"], data["ml"])))
assert len(groups) == 12
trials, curves = [], []
for mesh, height, ml in groups:
    t = data[(data["mesh"] == mesh) & (data["h"] == height) & (data["ml"] == ml)]
    np.testing.assert_array_equal(t["angle"], angle)
    np.testing.assert_allclose(t["kpc"], radius, rtol=1.e-10)
    vq, vb = t["vq"], t["vb"]
    required = (vq**2-vb**2)/radius
    for name, acc in fields.items():
        keys = dict(mesh=int(mesh), h=height, ml=ml, halo=name)
        v = np.sqrt(vb**2+acc*radius)
        delta = v-vq
        shape = v/v[7]-vq/vq[7]
        u, uq = contrasts(v), contrasts(vq)
        da, dq = changes(acc), changes(required)
        trials.append(dict(**keys, peak=max(abs(delta)), rms=np.sqrt(np.mean(delta**2)),
                           shape_max=max(abs(shape)), min_dv=min(delta), max_dv=max(delta),
                           U1=u[0], U2=u[1], Q1=uq[0], Q2=uq[1],
                           dark1=da[0], dark2=da[1], req1=dq[0], req2=dq[1]))
        for i, a in enumerate(angle):
            curves.append(dict(**keys, angle=a, kpc=radius[i], vb=vb[i], vq=vq[i], v=v[i],
                               delta=delta[i], ratio_difference=shape[i],
                               dark=acc[i]*ACC, required=required[i]*ACC))
assert len(trials) == 84 and len(curves) == 1008
write("comparisons", trials)
write("curves", curves)
print(json.dumps(dict(n=n, star20=star20, axis=axis.tolist(), quadrature_max_abs=err,
                      min_count=int(min(counts)), max_count=int(max(counts)),
                      acceleration_unit="1e-12 m/s^2", velocity_unit="km/s",
                      nominal=[t for t in trials if t["mesh"] == 1024 and t["h"] == .2
                               and t["ml"] == .5 and t["halo"] in ("sphere", "plane114_104")]),
                 indent=2, allow_nan=False))
