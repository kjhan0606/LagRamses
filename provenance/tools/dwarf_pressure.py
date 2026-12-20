"""Use only synthetic line centroids and the previous acceleration solutions."""
import csv
import itertools
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from dwarf_beam import score, solutions, write

stages = ("circular", "raw", "exact", "no_grad", "fixed", "alternate")
disc = ("gal", "task", "inc", "gas", "light", "ml", "mesh")
fields = disc + ("width", "u", "v", "host", "law")
dtype = [(k, "i4" if k in ("gal","task","width","u","v") else "f8" if k in ("inc","ml")
          else "U16") for k in fields] + [(k, "f8") for k in stages]


def profile(r, mid, width, u, v):
    t = np.tanh((r-mid)/width)
    s = ((u+v)+(v-u)*t)/2
    return s*s, s*(v-u)*(1-t*t)*r/width


def key(t):
    return tuple(str(t[k]) for k in disc + ("host", "law", "width", "sigma"))


with open("contrasts.csv") as f:
    previous = {key(t): t for t in csv.DictReader(f)
                if t["response"] == "1.0" and t["azimuths"] == "256" and int(t["sigma"]) > 0}
assert len(previous) == 512*6
diagnostics, replay, records = [], [], []
velocities = {47: [], 133: []}
angles = {}
worst = 0.
min_total = np.inf
for d, law, v2, a, x, slopes, kernels, circ in solutions(diagnostics, replay):
    gal = d["gal"]
    n = len(a)
    angles[gal] = a
    mid, width = (a[-1]+a[0])/2, (a[-1]-a[0])/2
    T = kernels[1.,256][0]
    for u, v in itertools.product(range(6,11), repeat=2):
        disp, gradient = profile(x, mid, width, u, v)
        eps = 1.e-5
        plus, minus = (profile(a*np.exp(h), mid, width, u, v)[0] for h in (eps, -eps))
        np.testing.assert_allclose((plus-minus)/(2*eps), gradient[:n], atol=3.e-7, rtol=2.e-8)
        for j in (1,2):
            p = disp*slopes[j]+gradient
            total = v2+p
            min_total = min(min_total, float(total.min()))
            if total.min() <= 0:
                raise ValueError((d,law,j,u,v,total.min(),"stationary solution invalid"))
            mixed = T@np.sqrt(total[n:])
            assert min(mixed) > 0
            trial = dict(**d, width=j, u=u, v=v, law=law)
            corrections = (p[:n], disp[:n]*slopes[j][:n], 64*slopes[j][:n], 64*slopes[3-j][:n])
            adjusted = mixed**2-np.stack(corrections)
            assert adjusted.min() > 0
            vals = [circ, score(mixed,a)] + [score(z,a) for z in np.sqrt(adjusted)]
            if u == v and u in (6,8,10):
                old = previous.pop(key(dict(**trial, sigma=u)))
                worst = max(worst, abs(vals[1]-float(old["beam"])), abs(vals[2]-float(old["corrected"])))
            records.append(tuple(trial[k] for k in fields) + tuple(vals))
            velocities[gal].append(mixed)
assert not previous and worst < 1.e-12 and len(replay) == 512
data = np.array(records,dtype=dtype)
assert len(data)==25600
np.savez_compressed("trials.npz", data=data, **{"speeds"+str(g):np.array(v) for g,v in velocities.items()},
                    **{"angles"+str(g):a for g,a in angles.items()})


def blocks(tab, q, h, mode):
    if mode == "free":
        for chunk in range(0,len(q),96):
            yield q[chunk:chunk+96,None], h[None,:]
    else:
        names = fields[:10] if mode == "paired" else disc
        def partition(ids):
            result = {}
            for i in ids:
                item = tuple(tab[i][k] for k in names)
                result.setdefault(item,[]).append(i)
            return result
        first, second = partition(q), partition(h)
        assert first.keys() == second.keys()
        if mode == "paired":
            assert all(len(xx)==1 for xx in first.values())
            yield (np.array([first[k][0] for k in second for _ in second[k]]),
                   np.array([j for vals in second.values() for j in vals]))
        else:
            for k in first:
                yield np.array(first[k])[:,None], np.array(second[k])[None,:]


def closest(tab, logv, q, h, mode):
    best, best_s = (np.inf,0,0), (np.inf,0,0)
    count = 0
    for i,j in blocks(tab,q,h,mode):
        gap = abs(tab["raw"][i]-tab["raw"][j])
        count += gap.size
        # Minimax after fitting a common multiplicative velocity scale.
        d = logv[i,0]-logv[j,0]
        lo,hi = d,d
        for k in range(1, logv.shape[1]):
            d = logv[i,k]-logv[j,k]
            lo,hi = np.minimum(lo,d), np.maximum(hi,d)
        def pair(metric):
            pos = np.unravel_index(np.argmin(metric),metric.shape)
            l,r = np.broadcast_arrays(i,j)
            return float(metric[pos]),int(l[pos]),int(r[pos])
        best = min(best,pair(.5*(hi-lo)))
        best_s = min(best_s,pair(gap))
    return best, best_s, count


ranges, pairs, curves = [], [], []
for gal in (47,133):
    tab = data[data["gal"]==gal]
    speed = np.array(velocities[gal])
    logv = np.log(speed)
    assert len(speed)==len(tab)
    np.testing.assert_allclose(tab["raw"],[score(t,angles[gal]) for t in speed],atol=1.e-12)
    for bound in (1,2):
        ok = (abs(tab["u"]-8)<=bound)&(abs(tab["v"]-8)<=bound)
        q = np.where(ok & (tab["law"]=="vq"))[0]
        for law in ("vq","fire","core_fixed"):
            h = np.where(ok & (tab["law"]==law))[0]
            i,j = next(blocks(tab,q,h,"paired"))
            assert len(i)==len(j)==len(h)
            for name in stages:
                s = tab[name]
                diff = s[i]-s[j]
                ranges.append(dict(gal=gal, bound=bound, law=law, stage=name,
                                   n=len(h), positive=int((s[h]>0).sum()), low=min(s[h]), high=max(s[h]),
                                   gap=min(s[q])-max(s[h]), paired_min=min(diff), paired_max=max(diff),
                                   bias=max(abs(s[h]-tab["circular"][h]))))
            if law=="vq":
                continue
            for mode in ("paired","disc","free"):
                (err,l,r),(small,ls,rs),count = closest(tab,logv,q,h,mode)
                delta = logv[l]-logv[r]
                scale = np.exp(.5*(min(delta)+max(delta)))
                np.testing.assert_allclose(max(abs(np.log(speed[l]/(speed[r]*scale)))),err,atol=1.e-13)
                tag = dict(gal=gal,bound=bound,law=law,mode=mode)
                pairs.append(dict(**tag,pairs=count,log_error=err,percent=100*np.expm1(err),scale=scale,
                                  q=l,halo=r,shape_dS=tab["raw"][l]-tab["raw"][r],
                                  min_abs_dS=small,q_s=ls,halo_s=rs))
                for k,angle in enumerate(angles[gal]):
                    curves.append(dict(**tag,angle=angle,vq=speed[l,k],vh=speed[r,k],
                                       vh_scaled=scale*speed[r,k],log_residual=delta[k]-np.log(scale)))
write("ranges",ranges)
write("closest",pairs)
write("witnesses",curves)
print(json.dumps(dict(size=len(data),min_v2=min_total, constant_replay=worst,
                      paired_shapes=len(pairs)),indent=2,allow_nan=False))
