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


def test(mode):
    print(config, mode, flush=True)
    bar = make_sphere() if mode == "sphere" else poisson(assign(pieces, n, dx), dx, .25)
    solutions = {}
    for num, offset in [(256,0.), (512,.5), (2048,0.)]:
        theta = (np.arange(num)+offset)*2*np.pi/num
        rays = np.cos(theta[:,None])*e1 + np.sin(theta[:,None])*e2
        grid = np.linspace(7.,9.,201)
        g = np.array([mean(bar,r,rays) for r in grid])
        found = {}
        for b in (9.75,10.25,10.5,11.5):
            target = mean(bar,b,rays)
            assert target > 0
            cuts = np.flatnonzero((g[:-1]-target)*(g[1:]-target) < 0)
            hits = []
            for i in cuts:
                a = brentq(lambda r:mean(bar,r,rays)/target-1.,grid[i],grid[i+1],xtol=1.e-11)
                mismatch = abs(mean(bar,a,rays)/target-1.)
                assert mismatch < 1.e-10
                hits.append((a,mismatch))
            scan.append(dict(config=config,mode=mode,angles=num,b=b,roots=len(hits),
                             radii=" ".join("%.12f"%a for a,_ in hits)))
            if len(hits) == 1:
                found[b] = (hits[0][0],target*SI,hits[0][1])
        solutions[num] = (rays,found)
    q = bar + poisson(phantom(bar, dx), dx)
    for num,(rays,found) in solutions.items():
        for b,(a,target,mismatch) in found.items():
            u,v = [mean(q,r,rays)*SI for r in (a,b)]
            if b == 10.25:
                old, = [t for t in ref if t["config"]==config and t["mode"]==mode and int(t["angles"])==num]
                np.testing.assert_allclose([a,np.log10(v/u)], [float(old["a"]),float(old["log_ratio"])],
                                           atol=1.e-9,rtol=0)
            rows.append(dict(config=config,mode=mode,angles=num,a=a,b=b,g=target,mismatch=mismatch,
                             inner_Q=u,outer_Q=v,delta=np.log10(v/u)))
        for b,d in ((9.75,10.25),(10.5,11.5)):
            if b not in found or d not in found:
                continue
            a,c = found[b][0],found[d][0]
            radii = np.array([a,b,c,d])
            x,y = np.log10([b/a,d/c])
            w = np.array([-y,y,x,-x])/(x+y)
            forces = np.array([[mean(field,r,rays)*SI for r in radii] for field in (bar,q)])
            assert forces.min()>0 and np.diff(np.sort(radii)).min()>0
            local = forces[0]/(-np.expm1(-np.sqrt(forces[0]/1.2e-10)))
            C = np.log10(forces[1])@w
            np.testing.assert_allclose([np.log10(forces[0])@w, np.log10(local)@w,
                                        np.log10(forces[1]*1.7*(radii/9.)**(-.38))@w],
                                       [0.,0.,C],atol=2.e-10,rtol=0)
            contrasts.append(dict(config=config,mode=mode,angles=num,a=a,b=b,c=c,d=d,
                                  spacing=np.diff(np.sort(radii)).min(),passes=int(min(b-a,d-c)>=2.),
                                  pair1=np.log10(forces[1,1]/forces[1,0]),pair2=np.log10(forces[1,3]/forces[1,2]),
                                  Q=C,bar=np.log10(forces[0])@w,local=np.log10(local)@w))


ref = read("previous.csv")
scan, contrasts = [], []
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
write("scan",scan)
write("contrasts",contrasts)
assert len(scan)==72
assert sum(t["b"]==10.25 for t in rows)==18
print("FIRE_DOUBLE_VERIFIED")
