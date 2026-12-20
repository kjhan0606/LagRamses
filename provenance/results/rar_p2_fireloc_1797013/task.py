"""Assign log predictive odds to intrinsic and extracted radii separately."""
import sys
from itertools import permutations
import numpy as np
import csv
from scipy.special import logsumexp

sys.path.insert(0,".")
from predict import predict,write

def partition(values,n):
    # Mean incremental log odds over all n! orders, point by point.
    result = np.zeros((n,*values[0].shape))
    totals = []
    for order in permutations(range(n)):
        state = 0
        delta = []
        for j in order:
            new = state+(1<<j)
            inc = values[new]-values[state]
            result[j] += inc
            delta.append(inc)
            state = new
        totals.append(np.sum(delta,axis=0))
    result /= len(totals)
    for path in (result.sum(axis=0),*totals):
        np.testing.assert_allclose(path,values[-1],atol=1.e-8,rtol=0)
    return result

# Independent efficiency, symmetry, dummy and interaction tests.
control = np.array([0,1,1,6,0,1,1,6])[:,None]
np.testing.assert_allclose(partition(control,3)[:,0],[3.,3.,0.])
d = np.load("components.npz",allow_pickle=False)
ids,C,parts = d["ids"],d["C"],d["parts"]
assert list(d["models"])==["QUMOND","NFW","m11i","m11e"]
with open("previous.csv") as f:
    baseline = [r for r in csv.DictReader(f) if r["selection"]=="all" and
                r["pc"]=="100" and r["sigma"]=="0" and float(r["weight"])==0]
train = ids<1024
test = ids>=1536
assert not np.intersect1d(ids[test],ids[train]).size
assert test.sum()==428
truth = parts[test,3].sum(axis=1)
library = parts[train].transpose(1,0,2,3)
full = library.sum(axis=2)
seeds = np.arange(912001,912017)
observations = []
for seed in seeds:
    rng = np.random.default_rng(seed)
    noise = rng.normal(size=(2048,21))@np.linalg.cholesky(C).T
    sign = rng.choice([-1.,1.],(2048,1))
    observations.append(sign[ids[test]]*truth+noise[ids[test]])
y = np.array(observations)
outputs,attr,checks,archive = [],[],[],{}

def score(lib,cols):
    inv = np.linalg.inv(np.linalg.cholesky(C[np.ix_(cols,cols)]))
    obs = y[:,:,cols]@inv.T
    q,n,i = [predict(m[:,cols]@inv.T,obs) for m in lib[:3]]
    return q-(np.logaddexp(n,i)-np.log(2.))

def report(mode,n,values):
    assert np.isfinite(values).all()
    z = partition(values,n)
    archive[mode] = values
    archive[mode+"_terms"] = z
    for mask,v in enumerate(values):
        prob = (v>=np.log(10.)).mean(1)
        outputs.append(dict(mode=mode,mask=mask,mean_log_odds=v.mean(),median_log_odds=np.median(v),
            strong=prob.mean(),min_trial=prob.min(),max_trial=prob.max()))
    for j,a in enumerate(z):
        drop = values[-1]-values[(1<<n)-1-(1<<j)]
        attr.append(dict(mode=mode,band=j,mean=a.mean(),median=np.median(a),q16=np.quantile(a,.16),
            q84=np.quantile(a,.84),trial_min=a.mean(axis=1).min(),trial_max=a.mean(axis=1).max(),
            positive=(a>0).mean(),drop_mean=drop.mean()))

# Only the three observed annuli change. Marginalize over the missing
# channels by taking the covariance submatrix before whitening.
detected = np.zeros((8,len(seeds),test.sum()))
for mask in range(1,8):
    cols = np.array([j for j in range(21) if mask & (1<<(j//7))])
    detected[mask] = score(full,cols)
    if mask in (6,7):
        feat = "lines" if mask==7 else "outer"
        for seed,v in zip(seeds,detected[mask]):
            old, = [r for r in baseline if int(r["seed"])==seed and r["feature"]==feat]
            assert abs((v>=np.log(10.)).mean()-float(old["false_Q"]))<1.e-12
            checks.append(dict(seed=seed,feature=feat,strong=(v>=np.log(10.)).sum()))
report("observed",3,detected)
print("VALIDATED_OBSERVED",flush=True)

# For a band switched off, all three fitted hypotheses use the same
# donor streaming field at the *template* distance and gas dispersion.
# Do not use the distance or rotation sense of the test draw in the fit.
source = np.zeros((16,len(seeds),test.sum()))
for mask in range(16):
    keep = np.array([bool(mask & (1<<j)) for j in range(4)])
    lib = np.where(keep[None,None,:,None],library,library[3:4]).sum(axis=2)
    source[mask] = score(lib,np.arange(21))
np.testing.assert_allclose(source[0],0.,atol=1.e-10)
np.testing.assert_allclose(source[-1],detected[-1],atol=1.e-9)
report("intrinsic",4,source)
write("rates",outputs)
write("attribution",attr)
write("checks",checks)
np.savez_compressed("scores.npz",seeds=seeds,slots=ids[test],**archive)
print("HALO_LOCATION_VERIFIED")
