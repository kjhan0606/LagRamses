"""Apply the fixed m11b redistribution at the original ring centres of every host."""
import csv
import sys
import numpy as np

sys.path.insert(0, ".")
import response as op
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write


def read(f):
    with open(f + ".csv") as stream:
        return list(csv.DictReader(stream))


def interpolate(phi, dx):
    sample = field_at(phi, dx, points).reshape(len(nodes), len(rays), 3)
    return -(sample*rays).sum(axis=-1).mean(axis=1)*SI


def contrast(a):
    i, j = a[ids]
    assert min(i, j) > 0
    return np.log10(j/i)


check()
name = sys.argv[1]
with np.load("particles.npz", allow_pickle=False) as src:
    normal = frame(src["gas"], 10.)
    gas, stars, dm = [src[k][:, :4].astype(float) for k in ("gas", "star", "dm")]
e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal, e1)
theta = np.arange(256)*2*np.pi/256
rays = np.cos(theta[:,None])*e1 + np.sin(theta[:,None])*e2
nodes = np.arange(1,161)/8
points = (nodes[:,None,None]*rays).reshape(-1,3)
ids = np.searchsorted(nodes, [8.25,10.25])
template = read("template")
assert len(template)==10 and {t["grid"] for t in template}=={"fine"}
prior = np.array([float(t["change"]) for t in template])
R = np.hypot(gas[:,:3]@e1, gas[:,:3]@e2)
assert R.max() <= 20.
group = np.searchsorted([float(t["end"]) for t in template[:-1]], R, side="right")
mass = np.bincount(group, weights=gas[:,3], minlength=10)
assert min(mass)>0

# Reuse the transpose of the measured Newtonian accelerations only.
op.gas, op.group, op.rays, op.n, op.dx = gas, group, rays, 512, .125
db = np.array([op.annuli(op.transpose_ring(r)) for r in nodes[ids]])*SI
constraints = np.vstack([mass, db])
scaled = constraints/np.linalg.norm(constraints, axis=1)[:,None]
_, sv, vh = np.linalg.svd(scaled, full_matrices=False)
assert sv[-1] > 1.e-9
x = prior - vh.T@(vh@prior)
x *= min(1., .2/np.max(abs(x)))
assert np.max(abs(x)) <= .20000001 and np.linalg.norm(x)>1.e-10
np.testing.assert_allclose(scaled@x, 0., atol=1.e-12)
overlap = prior@x/(np.linalg.norm(x)*np.linalg.norm(prior))
write("direction", [dict(host=name, start=t["start"], end=t["end"], gas=mass[j],
                         template=prior[j], change=x[j], db1=db[0,j], db2=db[1,j],
                         cosine=overlap, condition=sv[0]/sv[-1]) for j,t in enumerate(template)])
print("DIRECTION_FIXED", name, overlap, flush=True)

ref = [t for t in read("archive") if t.get("halo",name)==name]
assert len(ref)==480
windows = [t for t in read("windows") if t["host"]==name and float(t["r"]) in nodes[ids]]
assert len(windows)==2
eligible = int(all(int(t["eligible"]) for t in windows))
curves, scores = [], []
for n, length in ((512,64.),(256,64.),(384,96.)):
    dx = length/n
    archive = [t for t in ref if int(t["n"])==n]
    archive.sort(key=lambda t: float(t.get("radius",t.get("R"))))
    np.testing.assert_array_equal([float(t.get("radius",t.get("R"))) for t in archive], nodes)
    halo = interpolate(poisson(assign([dm], n, dx), dx, .25), dx)
    for s in (0, -1, 1):
        particles = gas.copy()
        particles[:,3] *= 1+s*x[group]
        np.testing.assert_allclose(particles[:,3].sum(), gas[:,3].sum(), rtol=1.e-11)
        phi = poisson(assign([particles, stars], n, dx), dx, .25)
        bar = interpolate(phi, dx)
        gen = interpolate(poisson(phantom(phi,dx),dx),dx)
        del phi
        fields = dict(bar=bar, total=bar+halo, Q=bar+gen)
        assert min(fields["total"].min(),fields["Q"].min())>0
        if s==0:
            original = bar.copy()
            for key, values in fields.items():
                np.testing.assert_allclose(values,[float(t[key]) for t in archive],rtol=1.e-8,atol=1.e-23)
        error = np.max(abs(bar[ids]/original[ids]-1))
        if n==512:
            assert error < 1.e-10
        meta = dict(host=name, n=n, length=length, sign=s)
        scores.append(dict(**meta, eligible=eligible, max_baryon_shift=error,
                           moved=.5*abs(s)*(mass@abs(x))/mass.sum(), cosine=overlap,
                           **{k:contrast(v) for k,v in fields.items()}))
        for j,r in enumerate(nodes):
            curves.append(dict(**meta,r=r,**{k:v[j] for k,v in fields.items()}))
        print(n, s, error, flush=True)
assert len(scores)==9 and len(curves)==1440
write("profiles",curves)
write("contrast",scores)
print("RADIAL_TRANSFER_VERIFIED")
