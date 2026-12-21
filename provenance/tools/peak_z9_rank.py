"""Assess the rank dependence and direction of proximity in the same periodic box."""
import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

cat = np.load("peaks/catalogue.npz",allow_pickle=False)
q,l = (cat[k+"_xyz"] for k in "ql")
assert len(q)==56 and len(l)==7649
base = json.loads(Path("previous.json").read_text())
old = np.load("match/controls.npz",allow_pickle=False)["shifts"]
rng = np.random.default_rng(2026122102)
all_shifts = np.unravel_index(rng.choice(256**3-1,5000,replace=False)+1,(256,)*3)
seen = set(map(tuple,old))
extra = np.array([v for v in zip(*all_shifts) if v not in seen][:3584])
shifts = np.vstack(([0,0,0],old,extra))
assert len(np.unique(shifts,axis=0))==len(shifts)==4096
qshift = (q[None,:,:]+shifts[:,None,:])%256
tree = cKDTree(q,boxsize=256)


def describe(a):
    return dict(real=float(a[0]),median=float(np.median(a[1:])),
                interval=np.quantile(a[1:],[.025,.975]).tolist(),
                translations_at_most=int(np.sum(a[1:]<=a[0])))


ranks = [28,56,112,224,448,896,1792,3584,7649]
rows = {}
series = []
for n in ranks:
    pts = l[:n]
    dist = cKDTree(pts,boxsize=256).query(qshift)[0]
    med = np.median(dist,axis=1)
    if str(n) in base:
        prior = base[str(n)]
        np.testing.assert_allclose(med[0],prior["real_median"])
        np.testing.assert_allclose(np.quantile(med[1:512],[.025,.5,.975]),prior["controls"])
    rows[n] = dict(forward=describe(med),n_close=int((dist[0]<=4).sum()))
    series.append(med)
    if n==56:
        rev = tree.query((pts[None,:,:]-shifts[:,None,:])%256)[0]
        # Periodic distances in both directions against direct pairwise distances.
        d = ((q[:,None,:]-pts[None,:,:]+128)%256)-128
        pair = np.linalg.norm(d,axis=2)
        np.testing.assert_allclose(dist[0],pair.min(1))
        np.testing.assert_allclose(rev[0],pair.min(0))
        rows[n]["reverse"] = describe(np.median(rev,axis=1))
        rows[n]["symmetric"] = describe(np.median(np.hstack((rev,dist)),axis=1))
        rows[n]["smallest"] = float(pair.min())
        m = np.median(np.delete(dist[0][None,:].repeat(56,axis=0).ravel(),
                                np.arange(0,56**2,57)).reshape(56,55),axis=1)
        rows[n]["leave_one_out"] = [float(m.min()),float(m.max())]
        # Keep all spatial coordinates fixed and randomize which peaks enter the top 56.
        all_d = ((q[:,None,:]-l[None,:,:]+128)%256)-128
        distances = np.linalg.norm(all_d,axis=2)
        draws = [rng.choice(len(l),56,replace=False) for _ in range(4095)]
        thinning = np.array([np.median(distances[:,i].min(1)) for i in draws])
        rows[n]["random_subsets"] = describe(np.r_[med[0],thinning])

# Each translation has the same distance definition, thresholds and standardization.
values = np.stack(series)
score = (values.mean(axis=1,keepdims=True)-values)/values.std(axis=1,keepdims=True)
maxima = score.max(axis=0)
for i,n in enumerate(ranks):
    rows[n]["translations_any_rank_at_least"] = int((maxima[1:]>=score[i,0]).sum())
    rows[n]["score"] = float(score[i,0])
print(json.dumps(dict(rows=rows,shifts=len(shifts)-1),indent=2,allow_nan=False))
