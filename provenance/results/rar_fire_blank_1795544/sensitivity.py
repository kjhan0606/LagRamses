"""Recompute the noise transfer after projecting out constant spectral baselines."""
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0,'.')
import forecast as fc
import noise as ns


def calibrate(report):
    z = np.load('weights.npz',allow_pickle=False)
    v,w = z['velocity'],z['weights']
    assert abs(v.sum())<1.e-10
    m = (w!=0).any(0)
    yy,xx = np.nonzero(m)
    excluded = {r["name"] for f in ("DR1_targets","DR1extra_targets","rings") for r in ns.read(f)}
    ch = {r["name"]:r for r in ns.read("DR1_chan")}
    places = {r["name"]:r for r in ns.read("placements")}
    old = json.loads(Path("noise.json").read_text())
    fields, save, probes = [], {}, {}
    for control in ns.read("controls"):
        name = control["name"]
        rec = places[name]
        data,blank,url,digest = ns.get_control(rec,ch[name],excluded)
        assert digest==control['sha256'] and url==control['url']
        chosen = old["fields"][name]["positions"]
        assert all(blank[y+yy,x+xx].all() for y,x in chosen)
        a = np.stack([data[:,y+yy,x+xx]@w[:,m].T for y,x in chosen])
        a *= report["rms_corrected"]*18518.5185/float(rec["rms"])
        np.testing.assert_allclose(ns.moments(a,12),old["fields"][name]["lags"],atol=1e-16)
        save["control_"+rec["field_id"]] = a
        b = a-a.mean(axis=1,keepdims=True)
        fields.append(ns.moments(b,12))
        for length in (51,73,103):
            if a.shape[1]<length:
                continue
            k = (103-length)//2
            win = v[k:k+length]
            def project(u):
                return np.lib.stride_tricks.sliding_window_view(u,length,axis=1)@win
            np.testing.assert_allclose(project(a),project(b),rtol=0,atol=1e-11)
            probes.setdefault(length,[]).append((ns.moments(project(b),0)[0],fields[-1]))
    summary = {}
    for length, values in probes.items():
        k=(103-length)//2
        win=v[k:k+length]
        subset = np.mean([f[1] for f in values],axis=0)
        observed = np.mean([f[0] for f in values],axis=0)
        if length==103:
            np.testing.assert_allclose(observed,old['direct']['cov'])
        summary[str(length)] = dict(count=len(values),direct=ns.describe(observed),
             centered={str(c):ns.describe(ns.contract(subset[:c+1],win)) for c in (2,4,12)})
    means = np.mean(fields,axis=0)
    block = {str(k):ns.describe(ns.contract(means[:k+1],v)) for k in (0,1,2,4,8,12)}
    scenarios = {f"centered_{k}":np.array(block[str(k)]["cov"]) for k in (2,4,12)}
    scenarios["uncentered_2"]=np.array(old["pooled"]["2"]["cov"])
    scenarios["direct_3fields"]=np.array(old["direct"]["cov"])
    for c in scenarios.values():
        np.linalg.cholesky(c)
    return scenarios,dict(centered=block,window=summary),save


def main():
    src, stars, gas, field, response, cov, report = fc.setup()
    empirical, summary, save = calibrate(report)
    Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print("Verified blank apertures",flush=True)
    draws = np.load("draws.npz",allow_pickle=False)
    order = json.loads(Path("contract.json").read_text())["candidate_order"]
    rng = np.random.default_rng(fc.SEED)
    sigma = rng.choice(fc.ins.SIGMAS,4096)
    delta = rng.normal(0.,5.,4096)
    sorting = rng.permutation(4096)
    eps = rng.normal(size=(1024,3))
    sign = rng.choice([-1.,1.],1024)
    prior = fc.PRIORS[0]
    tag = "candidate"+str(order.index(fc.NAME))+"_"+prior+"_"
    donors = fc.halo_inputs()
    series, support = fc.forecasts(src,stars,gas,field,response,donors,draws,tag,prior,sigma,delta)
    mstar = draws[tag+"distance_mpc"]**2*float(fc.beam.one("stellar",prior=prior,
                                template_lines="1")["enclosed_stellar_mass_per_DA_Mpc2"])
    stats=[]
    for halo in ("NFW","m11i","m11e"):
        common = support[halo].copy()
        if halo in donors:
            common &= abs(np.log10(donors[halo][0]["Mstar90"]/mstar)) <= .3
        for model in ("QUMOND",halo):
            for p in (False,True):
                assert np.max(series[model,p][2][common]) <= .001
        indices = sorting[common[sorting]][:2048]
        assert len(indices)==2048
        pair = [series[m,True][0][common] for m in ("QUMOND",halo)]
        positions = np.searchsorted(np.flatnonzero(common),indices)
        save[halo+"_pair"] = np.array(pair)
        save[halo+"_positions"] = positions
        save[halo+"_common"] = np.flatnonzero(common)
        for mode, c in {**cov, **empirical}.items():
            for start in (0,1):
                result=fc.classify(pair,c,positions,eps,sign,start,1.)
                if mode in cov:
                    ref, = [r for r in ns.read("previous") if r["prior"]==prior and r["halo"]==halo and
                           r["mode"]==mode and r["pressure"]=="1" and int(r["rings"])==3-start and float(r["noise_factor"])==1.]
                    for key,val in result.items():
                        np.testing.assert_allclose(val,float(ref[key]),atol=1.e-12,rtol=0)
                stats.append(dict(halo=halo,scenario=mode,rings=3-start,**result))
        print(halo,"checked",flush=True)
    fc.write("sensitivity",stats)
    np.savez("observed.npz",**save)


if __name__=='__main__':
    main()
