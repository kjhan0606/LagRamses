"""Transfer the fine-grid redistribution to other grids without refitting."""
import csv
import sys
import numpy as np

sys.path.insert(0, ".")
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write
from flux import faces, check_faces


def data(name):
    with open(name + ".csv") as f:
        return list(csv.DictReader(f))


def radial(p, coords, basis):
    vectors = field_at(p, dx, coords).reshape(-1, len(basis), 3)
    return -(vectors*basis).sum(axis=2).mean(axis=1)*SI


def contrast(a):
    assert min(a) > 0
    return np.log10(a[1]/a[0])


check()
check_faces()
with np.load("m11b_native.npz", allow_pickle=False) as src:
    normal = frame(src["gas"], 10.)
    gas, star, dm = (src[k][:, :4].astype(float) for k in ("gas", "star", "dm"))
e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal, e1)
theta = np.arange(2048)*2*np.pi/2048
rays = np.cos(theta[:,None])*e1 + np.sin(theta[:,None])*e2
ann = data("annuli")
profiles = {t["run"]:t for t in data("profiles")}
assert len(ann) == 10 and all(t["grid"] == "fine" for t in ann)
r = np.array([float(profiles["base"][k]) for k in ("inner","outer")])
points = (r[:,None,None]*rays).reshape(-1,3)
radii = np.hypot(gas[:, :3]@e1, gas[:, :3]@e2)
group = np.searchsorted([float(t["end"]) for t in ann[:-1]], radii, side="right")
delta = np.array([float(t["change"]) for t in ann])[group]
assert abs(delta).max() <= .2000001
archive = data("extended")
res = []
for n, box in ((256,64.), (384,96.), (512,64.)):
    dx = box/n
    dark = poisson(assign([dm], n, dx), dx, .25)
    halo = radial(dark, points, rays)
    base = [t for t in archive if t["halo"]=="m11b" and int(t["n"])==n]
    assert len(base) == 160
    test_pts = (np.array([float(t["radius"]) for t in base])[:,None,None]*rays[::8]).reshape(-1,3)
    np.testing.assert_allclose(radial(dark,test_pts,rays[::8]),
                               [float(t["total"])-float(t["bar"]) for t in base], rtol=1e-8, atol=1e-23)
    del dark
    for tag, s in (("base",0), ("fixed_minus",-1), ("fixed_plus",1)):
        changed = gas.copy()
        changed[:,3] *= 1+s*delta
        np.testing.assert_allclose(changed[:,3].sum(), gas[:,3].sum(), rtol=1e-11)
        phi = poisson(assign([changed,star], n, dx), dx, .25)
        b = radial(phi, points, rays)
        q = b+radial(poisson(phantom(phi, dx),dx), points, rays)
        if n == 512:
            np.testing.assert_allclose([*b, *q], [float(profiles[tag][k]) for k in ("b1","b2","Q1","Q2")],
                                       atol=0,rtol=1e-10)
        f = faces(phi, dx)
        del phi
        np.testing.assert_allclose(radial(poisson(f.pop("linear"),dx), points,rays),1.7*b,rtol=1e-9,atol=0.)
        fields = dict(baryons=b, halo=b+halo, original=q,
                      face=b+radial(poisson(f.pop("simple"),dx),points,rays),
                      exponential=b+radial(poisson(f.pop("exp"),dx),points,rays))
        if s == 0:
            original = fields
        for label, field in fields.items():
            v = np.sqrt(field*r/SI)
            res.append(dict(n=n,box=box,run=tag,model=label,g1=field[0],g2=field[1],
                            v1=v[0],v2=v[1],dex=contrast(field),
                            change=contrast(field)-contrast(original[label])))
        print(n, tag, flush=True)
assert len(res) == 45
write("transfer",res)
print("M11B_TRANSFER_VERIFIED")
