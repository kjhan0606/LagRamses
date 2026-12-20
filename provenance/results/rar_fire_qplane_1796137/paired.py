"""Compare three stellar principal planes using matched test draws and noise."""
from scipy.special import logsumexp
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
import forecast as fc
from mixture import signals
from shape import controls, write

TRUTHS = ("Q", "NFW", "m11q")
SETS = ("frozen", "local")


def main():
    prior = fc.PRIORS[0]
    z = np.load("observed.npz",allow_pickle=False)
    common, orig = signals(z)
    covs, windows = controls(z)
    src, stars, gas, field, response, _, _ = fc.setup()
    donors = fc.halo_inputs()
    draws = np.load("draws.npz", allow_pickle=False)
    order = json.loads(Path("contract.json").read_text())["candidate_order"]
    tag = f"candidate{order.index(fc.NAME)}_{prior}_"
    rng = np.random.default_rng(fc.SEED)
    sigma = rng.choice(fc.ins.SIGMAS,4096)
    delta = rng.normal(0.,5.,4096)
    host, spherical = donors["m11q"]
    bank = np.load("rings.npz",allow_pickle=False)
    np.testing.assert_array_equal(bank["radius"],spherical["radius"])
    frames = list(bank["normals"])
    assert frames==["short","middle","long"]
    labels = {"m11q":(host,spherical)}
    for j, normal in enumerate(frames):
        for ell in (0, 2, 8, 16, 32):
            index, = np.flatnonzero(bank["order"]==ell)
            m = bank["equivalent"][j,index]
            if not ell:
                np.testing.assert_allclose(m,spherical["dm_mass"],rtol=1.e-10)
            else:
                # This array supplies R^2 g_inward / G only. It is not an
                # enclosed mass for the purposes of mass matching.
                labels[f"{normal}{ell}"] = (host,dict(radius=bank["radius"],dm_mass=m))
    series, support = fc.forecasts(src,stars,gas,field,response,labels,draws,tag,prior,sigma,delta)
    pred = {("Q" if k=="QUMOND" else k):vals[0] for (k,p),vals in series.items() if p}
    for k,p in zip(("Q","NFW"),orig[:2],strict=True):
        np.testing.assert_allclose(pred[k][common],p,rtol=0,atol=1.e-9)
    split = json.loads(Path("split.json").read_text())
    tests = {k:np.array(split[prior+"_"+k]["test"]) for k in SETS}
    refs = {k:np.array(split[prior+"_"+k]["ref"]) for k in SETS}
    test = np.intersect1d(*tests.values())
    for r in refs.values():
        assert not np.intersect1d(test,r).size
    previous = json.loads(Path("previous.json").read_text())
    np.testing.assert_array_equal(test, previous["indices"])
    assert len(test)==754
    with open("previous.csv") as f:
        old = list(csv.DictReader(f))
    # Evaluate resolution effects at the actual emission samples.
    r = draws[tag+"distance_mpc"][test,None]*field["radius"]*1e3/fc.ARCSEC
    weights = field["intensity"]/field["intensity"].sum()
    assert r.min()>0 and r.max()<=bank["radius"][-1]
    diag = []
    for key in labels:
        assert support[key][test].all()
        delta_v = pred[key][test]-pred["m11q"][test]
        lost, clipped = [x[test] for x in series[key,True][1:]]
        no_pressure = series[key,False][2][test]
        diag.append(dict(model=key, min_radius=r.min(),max_radius=r.max(),
                         sub100pc_max=((r<.1)@weights).max(),max_clip=clipped.max(),
                         max_clip_circular=no_pressure.max(),max_lost=lost.max(),
                         **{f"median_d{j}":np.median(v) for j,v in enumerate(delta_v.T)},
                         **{f"p95_abs_d{j}":np.percentile(abs(v),95) for j,v in enumerate(delta_v.T)}))
    write("response_delta.csv",diag)
    rng = np.random.default_rng(20261223)
    ix = tests["frozen"]
    restore = np.argsort(ix)[np.searchsorted(np.sort(ix),test)]
    np.testing.assert_array_equal(ix[restore],test)
    sign = rng.choice([-1.,1.], (len(ix),1))[restore]
    threshold = np.log(10.)
    rows = []
    for name,w in windows.items():
        errors = w[rng.permutation(np.arange(len(ix))%len(w))][restore]
        for start in (0,1):
            c = np.mean([a for t,a in covs.items() if t!=name],axis=0)
            L = np.linalg.cholesky(c[start:,start:])
            def white(x):
                return np.linalg.solve(L,x[:,start:].T).T
            for key,ref in refs.items():
                templates = [white(pred[model][ref]) for model in ("Q","NFW")]
                def margin(y):
                    ll = []
                    for p in templates:
                        dot = y@p.T
                        ll.append(logsumexp(np.logaddexp(dot,-dot)-.5*np.sum(p*p,axis=1),axis=1))
                    return ll[0]-ll[1]
                scores = {truth:margin(white(v[test]*sign+errors)) for truth,v in pred.items()}
                base = scores["m11q"]
                for truth,b in scores.items():
                    assert np.isfinite(b).all()
                    metrics = dict(Q=(b>0).mean(),strong_Q=(b>=threshold).mean(),strong_NFW=(b<=-threshold).mean())
                    if truth in TRUTHS:
                        row, = [r for r in old if r["truth"]==truth and r["field"]==name and int(r["rings"])==3-start]
                        for k,v in metrics.items():
                            assert float(row[key+"_"+k])==v
                    diff = b-base
                    rows.append(dict(reference=key,field=name,rings=3-start,truth=truth,**metrics,
                              n=len(b),enter=int(((base<threshold)&(b>=threshold)).sum()),
                              leave=int(((base>=threshold)&(b<threshold)).sum()),
                              median_log_change=np.median(diff),p95_abs_log_change=np.percentile(abs(diff),95)))
    write("plane_scores.csv",rows)
    means = []
    for key in SETS:
        for n in (3,2):
            for label in pred:
                group = [r for r in rows if r["reference"]==key and r["rings"]==n and r["truth"]==label]
                assert len(group)==3
                means.append(dict(reference=key,rings=n,truth=label,
                             **{k:np.mean([r[k] for r in group]) for k in ("Q","strong_Q","strong_NFW")},
                             min_Q=min(r["strong_Q"] for r in group),max_Q=max(r["strong_Q"] for r in group),
                             enter=sum(r["enter"] for r in group),leave=sum(r["leave"] for r in group)))
    write("plane_means.csv",means)
    print("M11Q_PLANES_PAIRED",len(test),len(rows))


if __name__=="__main__":
    main()
