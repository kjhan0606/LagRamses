"""Off-plane restoring forces at fixed spherical radius and matched radial acceleration."""
import csv
import sys
import numpy as np

sys.path.insert(0, ".")
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write


def read(path):
    with open(path + ".csv") as stream:
        return list(csv.DictReader(stream))


def coordinates(normal):
    e = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    phi = np.arange(256) * (2*np.pi/256)
    rays = np.cos(phi[:, None])*e + np.sin(phi[:, None])*np.cross(normal, e)
    rings = nodes[:, None, None]*rays
    above = R[:, None, None]*rays
    delta = z[:, None, None]*normal
    xyz = np.concatenate([rings, above-delta, above+delta])
    np.testing.assert_allclose(np.linalg.norm(xyz, axis=2),
                               np.broadcast_to(np.r_[nodes, s, s][:, None], xyz.shape[:2]))
    return xyz, rays


def project(acc, normal, rays):
    eq = len(nodes)
    mid = -np.sum(acc[:eq]*rays, axis=2).mean(axis=1)
    lower, upper = np.split((acc[eq:]@normal).mean(axis=1), 2)
    return mid, (lower-upper)/2, (lower+upper)/2


def validate(n, xyz, rays):
    for q in (1., .71):
        axial = (xyz@n)[:, :, None]*n
        vec = xyz + (q**-2-1)*axial
        den = .73 + np.sum(xyz*vec, axis=2)
        force = -vec/den[:, :, None]**1.5 + np.array([.3, -.1, .8])
        mid, k, drift = project(force, n, rays)
        np.testing.assert_allclose(mid, nodes/(.73+nodes**2)**1.5, rtol=1.e-11)
        np.testing.assert_allclose(k, z/q**2/(.73+R**2+(z/q)**2)**1.5, rtol=1.e-11)
        np.testing.assert_allclose(drift, n@[.3, -.1, .8], atol=1.e-12)
        if q == 1.:
            np.testing.assert_allclose(k, mid[idx]*z/s, rtol=1.e-11)


def population(normal):
    height = stars[:, :3]@normal
    radius = np.linalg.norm(stars[:, :3]-height[:, None]*normal, axis=1)
    out = []
    for a, b in zip(R, z):
        mask = abs(radius-a)<.25
        counts = []
        for side in (-1, 1):
            m = stars[mask & (abs(height-side*b)<.25), 3]
            counts.append(m.sum()**2/(m@m) if m.size else 0.)
        out.append(min(counts))
    return np.array(out)


check()
name = sys.argv[1]
nodes = np.arange(1, 161)/8
s, z = np.array([(r, h) for r in np.arange(4.25, 10.5, .5) for h in (.5, 1., 2.)]).T
R = np.sqrt(s*s-z*z)
idx = np.searchsorted(nodes, s)
np.testing.assert_array_equal(nodes[idx], s)
prior = [x for x in read("archive") if x["host"]==name and x["sign"]=="0"]
window = {float(x["r"]): int(x["eligible"]) for x in read("windows") if x["host"]==name}
assert len(prior)==480
np.testing.assert_array_equal(sorted(window), np.arange(6,119)/8)
assert set(s).issubset(window)
with np.load("particles.npz", allow_pickle=False) as src:
    gas = src["gas"]
    axes = {cut: frame(gas, cut) for cut in (10, 5)}
    gas = gas[:, :4].astype(float)
    stars, dm = [src[k][:, :4].astype(float) for k in ("star", "dm")]
geom = {cut: coordinates(n) for cut, n in axes.items()}
counts = {cut: population(n) for cut, n in axes.items()}
for cut, normal in axes.items():
    validate(normal, *geom[cut])


def sample(phi, dx):
    results = {}
    for cut, normal in axes.items():
        xyz, rays = geom[cut]
        acc = field_at(phi, dx, xyz.reshape(-1,3)).reshape(xyz.shape)*SI
        assert np.isfinite(acc).all()
        results[cut] = project(acc, normal, rays)
    return results


planes, groups = [], {}
for n, L in ((256,64.), (384,96.), (512,64.)):
    dx = L/n
    dark = sample(poisson(assign([dm], n, dx), dx, .25), dx)
    phi = poisson(assign([gas, stars], n, dx), dx, .25)
    bar = sample(phi, dx)
    extra = sample(poisson(phantom(phi, dx), dx), dx)
    del phi
    ref = [t for t in prior if int(t["n"])==n]
    np.testing.assert_array_equal(nodes, [float(t["r"]) for t in ref])
    for cut, axis in axes.items():
        b, kb, ab = bar[cut]
        p, kp, ap = extra[cut]
        d, kd, ad = dark[cut]
        if cut == 10:
            for k, vals in dict(bar=b, total=b+d, Q=b+p).items():
                np.testing.assert_allclose(vals, [float(t[k]) for t in ref], rtol=1.e-8, atol=1.e-23)
        tilt = np.rad2deg(np.arccos(np.clip(axis@axes[10], -1., 1.)))
        for j, i in enumerate(idx):
            assert d[i] != 0
            m = p[i]/d[i]
            row = dict(host=name, cut=cut, tilt=tilt, s=s[j], z=z[j], R=R[j], n=n, L=L,
                       radial=window[s[j]], nstar=counts[cut][j], b=b[i], p=p[i], d=d[i],
                       kb=kb[j], kp=kp[j], kd=kd[j], ab=ab[j], ap=ap[j], ad=ad[j],
                       Q=kb[j]+kp[j], native=kb[j]+kd[j], sphere=kb[j]+(z[j]/s[j])*p[i],
                       matched=kb[j]+m*kd[j], scale=m)
            planes.append(row)
            groups.setdefault((cut,j), []).append(row)
    print(n, "baseline verified", flush=True)

summary = []
for key, rows in groups.items():
    base, wide, fine = rows
    assert [x["n"] for x in rows] == [256,384,512]
    positive = all(x[t]>0 for x in rows for t in ("p","d","Q","native","sphere","matched"))
    error = max(abs(x[t]/base[t]-1) for x in (wide, fine)
                for t in ("Q","native","sphere","matched")) if positive else None
    ok = int(fine["radial"] and positive and error<.05)
    out = dict(**fine, positive=int(positive), error=error, eligible=ok, traced=int(ok and fine["nstar"]>=100))
    for t in ("matched","native","sphere"):
        gap = [np.log10(x["Q"]/x[t]) for x in rows] if positive else []
        out["gap_"+t] = gap[-1] if gap else None
        out["stable_"+t] = int(bool(gap) and (min(gap)>0 or max(gap)<0))
        out["spread_"+t] = max(gap)-min(gap) if gap else None
    summary.append(out)
assert len(summary)==78 and len(planes)==234
write("planes", planes)
write("comparison", summary)
print("ZFORCE_VERIFIED")
