"""Conditional mock error rates on the fourth draw block of J130235."""
import json
from pathlib import Path
import sys
from scipy.special import logsumexp
from scipy.stats import beta
import numpy as np

# The import first replays all nominal scores and six stress cases.
import rar_paper2_dr2h_spectral as spec

m=spec.m
assert Path("stress.csv").read_bytes()==Path(sys.argv[5]).read_bytes()
base=Path(sys.argv[1])
idx=json.loads((base/"contract.json").read_text())["candidate_order"].index(spec.name)
order=np.random.default_rng(20261220).permutation(4096)
np.testing.assert_array_equal(order[:3072],spec.order)
assert len(set(order))==4096
# Keep the velocity window and response tables fixed. Extend the
# nuisance vectors only for the 1024 previously unused draw indices.
rng=np.random.default_rng(20261224)
spec.dispersion=np.r_[spec.dispersion,rng.choice(m.SIGMAS,1024)]
spec.systemic=np.r_[spec.systemic,rng.normal(0,5,1024)]
spec.slope=np.r_[spec.slope,rng.uniform(-.2,.2,1024)]
cov=spec.joint["autocorrelation_hanning"]
models=("qumond","nfw")
draws=np.load(base/"draws.npz")
signals={}
for model in models:
    for p in m.PRIORS:
        signals[p,model]=draws[f"candidate{idx}_{p}_{model}_kms"][order]
        np.testing.assert_array_equal(signals[p,model][:3072],spec.curves[p,model])

# Paired random errors across cases, independent calibration/test blocks.
noise=rng.multivariate_normal(np.zeros(36),cov,size=3072)
sign=rng.choice([-1,1],size=(3072,1))
scores={}
for band in ("r","g","z"):
    field=spec.field if band=="r" else spec.setup(*map(Path,sys.argv[1:3]),
        projection=(band+"_outer",band+"_geometry"))
    np.testing.assert_array_equal(field["weights"],spec.field["weights"])
    for model in models:
        for p in m.PRIORS:
            for strength in ((0.,.003) if model=="qumond" else (0.,)):
                scale=np.sqrt(spec.radial(p,strength)/spec.radial(p,0.))
                pred=np.stack([spec.compress(signals[p,model][i]*scale,i,field)[:,1:].ravel()
                               for i in range(1024,4096)])
                if band=="r" and strength==0:
                    np.testing.assert_allclose(pred[:2048],spec.record[p][model][1024:],atol=1e-11)
                y=pred*sign+noise
                for skip in (0,6):
                    ll=[]
                    for hypothesis in models:
                        ref=spec.record["mixed"][hypothesis][:1024,skip:]
                        ll.append(logsumexp(m.loglikelihood(y[:,skip:],ref,cov[skip:,skip:]),axis=1)-np.log(1024))
                    scores[skip,model,p,band,strength]=np.array(ll)
                print(band,model,p,strength,flush=True)

rows=[]
for skip in (0,6):
    cases={k[1:]:v for k,v in scores.items() if k[0]==skip}
    assert len(cases)==18
    # One rule for all scenarios. Only the first 2048 rows contribute
    # to thresholds and absolute predictive density checks.
    def cal(model):
        return np.stack([v[:,:2048] for k,v in cases.items() if k[0]==model])
    q,h=map(cal,models)
    lower=min(0.,np.quantile(q[:,0]-q[:,1],.025,axis=1).min())
    upper=max(0.,np.quantile(h[:,0]-h[:,1],.975,axis=1).max())
    floor_q=np.quantile(q[:,0],.05,axis=1).min()
    floor_h=np.quantile(h[:,1],.05,axis=1).min()
    assert lower<upper and np.isfinite([lower,upper,floor_q,floor_h]).all()
    for (model,p,band,strength),(a,b) in cases.items():
        choose_q=(a-b>upper)&(a>=floor_q)
        choose_h=(a-b<lower)&(b>=floor_h)
        assert not (choose_q&choose_h).any()
        hit,err=(choose_q,choose_h) if model=="qumond" else (choose_h,choose_q)
        assert err[:2048].mean()<=.026
        good,bad=int(hit[2048:].sum()),int(err[2048:].sum())
        rows.append(dict(rings=6-skip//6,truth=model,stellar=p,geometry=band,normal_a0=strength,
            lower=lower,upper=upper,floor_q=floor_q,floor_h=floor_h,correct=good,wrong=bad,
            inconclusive=1024-good-bad,wrong_rate=bad/1024,
            upper95_single=beta.ppf(.95,bad+1,1024-bad),
            upper95_family=beta.ppf(1-.05/36,bad+1,1024-bad)))
m.write("calibrated.csv",rows)
for n in (6,5):
    for model in models:
        subset=[r for r in rows if r["rings"]==n and r["truth"]==model]
        print(n,model,"min-max correct",min(r["correct"] for r in subset),max(r["correct"] for r in subset),
              "max wrong",max(r["wrong"] for r in subset),"max simultaneous upper",
              max(r["upper95_family"] for r in subset))
