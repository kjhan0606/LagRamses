"""Predict a third simulated halo with the frozen two-host reference distribution."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, ".")
import forecast as fc
from shape import controls, write
from mixture import signals, evidence, MODELS


def main():
    z = np.load("observed.npz", allow_pickle=False)
    common, orig = signals(z)
    assert len(common) == 2804
    covs, windows = controls(z)
    frozen = common[np.random.default_rng(20261221).permutation(len(common))[:1024]]
    src, stars, gas, field, response, _, _ = fc.setup()
    donors = fc.halo_inputs()
    assert set(donors) == {"m11q", "m11i", "m11e"}
    host = donors["m11q"][0]
    draws = np.load("draws.npz",allow_pickle=False)
    order = json.loads(Path("contract.json").read_text())["candidate_order"]
    rng = np.random.default_rng(fc.SEED)
    sigma = rng.choice(fc.ins.SIGMAS,4096)
    delta = rng.normal(0.,5.,4096)
    rows, split = [], {}
    for prior in fc.PRIORS:
        tag = "candidate"+str(order.index(fc.NAME))+"_"+prior+"_"
        use = donors if prior == fc.PRIORS[0] else {"m11q":donors["m11q"]}
        series, support = fc.forecasts(src,stars,gas,field,response,use,draws,tag,prior,sigma,delta)
        models = {("Q" if k=="QUMOND" else k):vals[0] for (k,p),vals in series.items() if p}
        mstar = draws[tag+"distance_mpc"]**2*float(fc.beam.one("stellar",prior=prior,
                            template_lines="1")["enclosed_stellar_mass_per_DA_Mpc2"])
        mask = np.abs(np.log10(host["Mstar90"]/mstar)) <= .3
        assert mask.sum() == host["selection"][prior]["n"]
        good = mask & support["m11q"]
        idx = np.flatnonzero(good)
        assert len(idx) > 1
        for name in ("QUMOND","NFW","m11q"):
            assert series[name,True][2][idx].max() <= .001
        plans = []
        if prior == fc.PRIORS[0]:
            for model, prev in zip(MODELS, orig, strict=True):
                np.testing.assert_allclose(models[model][common], prev, rtol=0., atol=1.e-9)
            plans.append(("frozen",frozen,np.setdiff1d(idx,frozen),MODELS))
        # Pairwise NFW control on the m11q mass window only, split before scoring.
        sample = np.random.default_rng(20261222).permutation(idx)
        half = min(len(idx)//2,1024)
        plans.append(("local",sample[:half],sample[half:2*half],("Q","NFW")))
        for label, ref, test, alternatives in plans:
            assert not np.intersect1d(ref,test).size and len(test)>0
            split[prior+"_"+label] = dict(ref=ref.tolist(),test=test.tolist(), eligible=len(idx),
                mass_matched=int(mask.sum()),shared_with_original=int(np.isin(test,common).sum()))
            rand = np.random.default_rng(20261223)
            sign = rand.choice([-1.,1.], (len(test),1))
            for name, w in windows.items():
                cov = np.mean([c for t,c in covs.items() if t!=name],axis=0)
                noise = w[rand.permutation(np.arange(len(test)) % len(w))]
                for start in (0,1):
                    chol = np.linalg.cholesky(cov[start:,start:])
                    def white(x):
                        return np.linalg.solve(chol,x[:,start:].T).T
                    for truth in ("Q","NFW","m11q"):
                        y = white(sign*models[truth][test]+noise)
                        ll = {t:evidence(white(models[t][ref]), y) for t in alternatives}
                        compare = {"NFW":ll["NFW"]}
                        if label == "frozen":
                            compare.update(m11i=ll["m11i"],m11e=ll["m11e"],
                                FIRE_pair=np.logaddexp(ll["m11i"],ll["m11e"])-np.log(2.),
                                all_three=logsumexp([ll[k] for k in MODELS[1:]],axis=0)-np.log(3.))
                        for alt, value in compare.items():
                            margin = ll["Q"]-value
                            assert np.isfinite(margin).all()
                            rows.append(dict(prior=prior,subset=label,rings=3-start,truth=truth,alternative=alt,
                                field=name,n=len(test),Q=(margin>0).mean(),strong_Q=(margin>=np.log(10.)).mean(),
                                strong_halo=(margin<=-np.log(10.)).mean()))
            print(prior,label,len(ref),len(test),flush=True)
    keys = ("prior","subset","rings","truth","alternative","n")
    unique = sorted({tuple(row[k] for k in keys) for row in rows})
    aggregate = []
    for group in unique:
        v = [r for r in rows if tuple(r[k] for k in keys)==group]
        assert len(v)==3 and {r["field"] for r in v}==set(windows)
        aggregate.append(dict(**dict(zip(keys,group)),**{m:np.mean([r[m] for r in v])
                            for m in ("Q","strong_Q","strong_halo")}))
    write("scores.csv",rows)
    write("aggregate.csv",aggregate)
    Path("split.json").write_text(json.dumps(split,indent=2)+"\n")


if __name__ == "__main__":
    main()
