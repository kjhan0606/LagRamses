"""Calibrate likelihood ratios on synthetic H I data for NGC 5105."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import logsumexp, ndtr, ndtri


def save(name, rows):
    with open(name + ".csv", "x") as stream:
        table = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


with open("labels.csv") as stream:
    labels = list(csv.DictReader(stream))
X = np.load("templates.npz", allow_pickle=False)["X"]
assert X.shape == (len(labels), 816) == (1458, 816) and np.isfinite(X).all()
assert all(int(row["id"]) == j for j, row in enumerate(labels))
models = ["Q", "m12r", "m12z"]
model = np.array([r["model"].split("_")[0] for r in labels])
D, ml, gas, left, right, sigma = np.array([
    [float(row[k]) for row in labels] for k in ["D", "ml", "gas", "left", "right", "sigma"]
])
assert len(set(zip(model,D,ml,gas,left,right,sigma))) == len(X)
grids = {"fixed": (left == 0) & (right == 0), "rigid": left == right, "varying": np.ones(len(X), bool)}
groups = {key: [np.flatnonzero(mask & (model == m)) for m in models] for key, mask in grids.items()}
assert [[len(i) for i in g] for g in groups.values()] == [[54]*3, [162]*3, [486]*3]
# Centre all means by the same offset. Whitening makes the noise iid N(0,1).
X -= X.mean(0)
alpha = .05
N = 8192
nominal = np.flatnonzero(grids["fixed"] & (sigma == 10.) & (model == "Q"))
assert len(nominal) == 18
matches = []
for i in nominal:
    d = np.linalg.norm(X-X[i], axis=1)
    for m in models[1:]:
        same = (D == D[i]) & (model == m)
        exact = (ml == ml[i]) & (gas == gas[i]) & (sigma == sigma[i]) & grids["fixed"]
        prev = np.inf
        for name, mask in [("known", exact), *grids.items()]:
            idx = np.flatnonzero(same & mask)
            j = idx[d[idx].argmin()]
            assert d[j] <= prev and d[j] > 0
            prev = d[j]
            matches.append(dict(q_id=i, halo_id=j, halo=m, grid=name, D=D[i], ml=ml[i], gas=gas[i],
                                fit_ml=ml[j], fit_gas=gas[j], fit_sigma=sigma[j], left=left[j], right=right[j],
                                d=d[j], simple_power=ndtr(d[j]-ndtri(1-alpha))))
save("closest", matches)

# Each class has the same number of equally weighted templates per grid.
# Test scores are log p(data | Q) minus log p(data | halo model).
half = .5*np.sum(X**2, axis=1)


def scores(z, idx):
    return z @ X[idx].T - half[idx]


def ratios(logs):
    q, r, z = logs
    return np.column_stack([q-r, q-z, q-np.logaddexp(r,z)+np.log(2)])


def simulate(truth, seed):
    rng = np.random.default_rng(seed)
    blocks = groups[truth]
    cases = [truth] if truth != "varying" else [truth, "fixed"]
    out = {k: np.empty((3,N,3)) for k in cases}
    for m, indexes in enumerate(blocks):
        for a in range(0, N, 512):
            ind = rng.choice(indexes, 512)
            z = X[ind] + rng.normal(size=(512, X.shape[1]))
            for k in cases:
                logs = [logsumexp(scores(z, idx), axis=1)-np.log(len(idx)) for idx in groups[k]]
                out[k][m,a:a+512] = ratios(logs)
    assert all(np.isfinite(v).all() for v in out.values())
    return out


# Check the Gaussian log ratio independently from squared distances in data space.
probe = X[nominal[:3]]
for grp in groups.values():
    terms = [scores(probe, b) for b in grp]
    direct = [-.5*np.sum((probe[:,None,:]-X[b])**2, axis=2) for b in grp]
    for a,b in zip(terms, direct):
        np.testing.assert_allclose(a-.5*np.sum(probe**2,axis=1)[:,None], b, atol=1.e-9,rtol=1.e-10)
    calc, ref = [ratios([logsumexp(v,axis=1) for v in arrays]) for arrays in (terms, direct)]
    np.testing.assert_allclose(calc, ref, atol=1.e-9,rtol=1.e-10)
print("GAUSSIAN_IDENTITY_VERIFIED", flush=True)

def interval(x):
    p = np.mean(x)
    n = len(x)
    t = ndtri(.975)
    norm = 1 + t*t/n
    mid = (p+.5*t*t/n)/norm
    half = t*np.sqrt(p*(1-p)/n+.25*t*t/n**2)/norm
    return dict(count=int(x.sum()), n=n, rate=p, lo=mid-half, hi=mid+half)


def cutoff(x):
    # Independent continuous draws have uniform ranks under the null.
    rank = int(np.ceil((len(x)+1)*(1-alpha)))
    return np.sort(x)[rank-1]


def mixed(draws):
    # One independent fair donor choice per synthetic galaxy.
    return np.where(draws[0],draws[1],draws[2])


rows = []
seeds = iter(np.random.SeedSequence(20261221).spawn(18))
summary = dict(seed=20261221, draws=N, alpha=alpha, conditions={})
data = np.load("templates.npz", allow_pickle=False)
C = data["cov"]
all_apertures = X
for resolution, rings in [("all", list(range(8))), ("sparse",[0,2,5,7])]:
    idx = np.array([2*j+k for j in rings for k in range(2)])
    sub = C[np.ix_(idx,idx)]
    summary["conditions"][resolution] = dict(condition=np.linalg.cond(sub), arcsec=[40+4*j for j in rings])
    transform = np.linalg.solve(np.linalg.cholesky(sub), np.linalg.cholesky(C)[idx])
    np.testing.assert_allclose(transform@transform.T, np.eye(len(idx)), atol=1.e-10)
    X = (transform@all_apertures.reshape(len(all_apertures),16,51)).reshape(len(all_apertures),-1)
    if resolution == "all":
        np.testing.assert_allclose(X, all_apertures, atol=1.e-9)
    half = .5*np.sum(X**2, axis=1)
    thresholds = {}
    for truth in grids:
        cal = simulate(truth, next(seeds))[truth]
        evaluation = simulate(truth, next(seeds))
        rng = np.random.default_rng(next(seeds))
        choice, test_choice = rng.integers(0,2,(2,N)).astype(bool)
        for j, halo in enumerate(["m12r","m12z","both"]):
            null = cal[j+1,:,j] if j<2 else mixed((choice,cal[1,:,j],cal[2,:,j]))
            thresholds[truth,halo] = cutoff(null)
            for fit, test in evaluation.items():
                limit = thresholds[fit,halo]
                values = [*test[:,:,j], mixed((test_choice,test[1,:,j],test[2,:,j]))]
                for m, scores_m in zip(models+["both"], values):
                    rows.append(dict(sample=resolution, truth=truth, fit=fit, halo=halo,
                                     generated=m, threshold=limit, **interval(scores_m>limit)))
        print(resolution,truth,"verified",flush=True)
assert len(rows)==96
save("rates",rows)
Path("design.json").write_text(json.dumps(summary, indent=2,allow_nan=False)+"\n")
plt.rcParams.update({"font.size":11,"legend.fontsize":11,"axes.labelsize":11,"axes.titlesize":11})
fig,axes = plt.subplots(1,2,figsize=(10.4,4.5),sharey=True)
fig.subplots_adjust(wspace=0,left=.08,right=.985,top=.98,bottom=.17)
for ax, outcome, title in zip(axes,["Q",None],["Power when QUMOND is true","False positive rate for halo models"]):
    ax.axhline(.05,ls="--",color=".55",lw=.9)
    for j,(halo,color,label) in enumerate(zip(["m12r","m12z","both"],["#185491","#c95015","#087859"],["m12r","m12z","Mixture"])):
        points = [r for r in rows if r["sample"]=="all" and r["halo"]==halo and r["generated"]==(outcome or halo)]
        assert [(p["truth"],p["fit"]) for p in points] == [(k,k) for k in grids]+[("varying","fixed")]
        y,lo,hi = np.array([[p[k] for p in points] for k in ("rate","lo","hi")])
        ax.errorbar(np.arange(4)+.18*(j-1), y, yerr=np.maximum([y-lo,hi-y],0), label=label, marker="os^"[j],
                    color=color,ms=6,capsize=3,linestyle="none")
    ax.set(xticks=range(4),xticklabels=["Fixed","One tilt","Varying\ntilt","Tilt\nignored"],xlim=(-.52,3.52),
           ylim=(-.04,1.25),yticks=np.arange(0,1.01,.2))
    ax.tick_params(direction="in",top=True,right=True,pad=6)
    ax.grid(axis="y",lw=.5,alpha=.25)
    ax.text(.5,.965,title,transform=ax.transAxes,ha="center",va="top")
    ax.legend(loc="upper center",bbox_to_anchor=(.5,.918),frameon=False,ncol=3,columnspacing=.9,handletextpad=.25)
axes[0].set_ylabel("Fraction classified as QUMOND")
fig.savefig("power.png",dpi=150)
print("M12_POWER_VERIFIED")
