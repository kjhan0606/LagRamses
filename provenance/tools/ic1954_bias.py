"""Sensitivity of the IC 1954 projected template comparison to a biased flow map."""
from pathlib import Path
import json
import sys
import numpy as np

from ic1954_beam import check
from ic1954_class import BAND, LABELS, REPEATS, beams, classify, extract, noise, tests, windows
from ic1954_flow import CASES, NEW, SEED, SNR, TRAIN, prepare
from ic1954_mock import inject
from ic1954_robust import threshold, wrong_score

ERRORS = (("ideal",0.,0.), ("phase5",5.,0.), ("phase10",10.,0.), ("phase20",20.,0.),
          ("scale25",0.,.25), ("scale50",0.,.5))
MODES = ("flow", "flow_geometry")


def plan():
    return dict(assumed_errors=ERRORS, units="phase degrees and fractional streaming amplitude",
                test="Replay 1794196 with the same noise. Apply both bias signs separately "
                     "to the projected streaming correction and keep both stipulated radial trends.",
                calibration="Max of 245th order statistics across the 72 training cells and "
                            "both signs for each bias size. Baseline uses the original ideal thresholds.",
                methods=MODES, observed_velocities=False)


def corrected(v, flow, quadrature, angle, fraction, sign):
    # The sky projection of a twofold flow at phase alpha + d is a linear
    # combination of the signals at alpha and alpha + 45 degrees.
    u = np.deg2rad(2*sign*angle)
    return v-(1.+sign*fraction)*(np.cos(u)*flow+np.sin(u)*quadrature)


def run(base, extra):
    assert __debug__
    tests()
    ref = json.loads(Path("original.json").read_text())
    orig = {(r["view"],tuple(r["seed"]),r["method"]):r for r in ref["records"]}
    previous = {(v["window"], v["origin"], v["geometry"], v["grid"], v["case"]):v["velocity"]
                for v in json.loads(Path("sky.json").read_text())["rows"]}
    assert len(previous)==96 and len(orig)==1728
    data, limits, checks = [], [], 0
    for j,(view, window) in enumerate(windows(base).items()):
        positions = {}
        bank, labels, corr, trials = prepare(base,extra,view,window,previous,positions=positions)
        w = window[0]
        # Obtain the quadrature from the actual injected velocity law.
        quad = {}
        for (name,sense,case), field in corr.items():
            if name not in {key[0] for key in trials}:
                continue
            xy, q = positions[name]
            if case in ("rising","flat"):
                quad[name,sense,case] = np.zeros_like(field)
                check(field,0.,atol=0.)
                continue
            radial, angle, twist = case if isinstance(case,tuple) else (case,37.,0.)
            base_curve = inject(xy,q,"flat" if radial=="flat_stream" else "rising")
            def sky(shift):
                return sense*(w @ (inject(xy,q,radial,angle+shift,twist)-base_curve))
            b = sky(45.)
            quad[name,sense,case] = b
            for shift in (-20.,5.,10.):
                check(-corrected(0.,field,b,shift,0.,1),sky(shift),rtol=0.,atol=1.e-12)
        chol = beams(window[2])
        def score(key, seed):
            name, sense, case, truth = key
            pair = [m for k,m in zip(labels,bank) if k[:2]==("survey",name)]
            assert len(pair)==2
            sigma = np.median(trials[name,sense,"flat","null"].max(axis=1))/SNR
            rng = np.random.default_rng(seed)
            x = np.concatenate([noise(rng,chol,BAND) for _ in range(REPEATS)])
            v,valid = extract(trials[key][None]+x*sigma,BAND)
            out = {}
            for tag, angle, gain in ERRORS:
                for sign in (-1,1):
                    y = corrected(v,corr[name,sense,case],quad[name,sense,case],angle,gain,sign)
                    for m,opts in zip(MODES,(bank,pair)):
                        ident = (tag,sign,m)
                        if sign==1 and (tag=="ideal" or case in ("flat","rising")):
                            out[ident] = out[tag,-1,m]
                        else:
                            out[ident] = (*classify(y,opts,"first"),valid)
            return out
        cut = {(tag,m):0. for tag,_,_ in ERRORS for m in MODES}
        for i,key in enumerate(trials):
            if key[2] not in TRAIN:
                continue
            samples = [score(key,[SEED,0,j,i,b]) for b in range(2)]
            for ident in samples[0]:
                tag,sign,m = ident
                c = threshold(np.concatenate([wrong_score(key[3],s[ident]) for s in samples]))
                cut[tag,m] = max(cut[tag,m],c)
        for (tag,m),value in cut.items():
            c = max(r["limit"] for r in ref["calibration"] if r["view"]==view and r["method"]==m)
            if tag=="ideal":
                check(value,c,atol=1.e-14,rtol=0.)
            limits.append(dict(view=view,error=tag,method=m,limit=value,ideal=c))
        for i,key in enumerate(trials):
            name,sense,case,truth = key
            if case not in NEW:
                continue
            seed = [SEED,1,j,i]
            scores = score(key,seed)
            def assigned(s,c):
                pred,margin,ok = s
                return np.where(~ok,3,np.where(margin>c,pred,2))
            for m in MODES:
                ideal = assigned(scores["ideal",1,m],cut["ideal",m])
                row = orig[view,tuple(seed),m]
                assert (name,sense,case,truth)==(row["name"],row["sense"],tuple(row["case"]),row["truth"])
                np.testing.assert_array_equal(np.bincount(ideal,minlength=4),np.sum(row["transition"],axis=0))
                checks += 1
                for tag,_,_ in ERRORS:
                    for sign in (-1,1):
                        s = scores[tag,sign,m]
                        old = assigned(s,cut["ideal",m])
                        new = assigned(s,cut[tag,m])
                        data.append(dict(view=view,geometry=name,sense=sense,case=case,truth=truth,
                                         seed=seed,error=tag,sign=sign,method=m,
                                         old=np.bincount(old,minlength=4).tolist(),
                                         new=np.bincount(new,minlength=4).tolist()))
    assert checks==432 and len(data)==5184
    Path("errors.json").write_text(json.dumps(dict(plan=plan(),limits=limits,checks=checks,records=data),
                                             separators=(",",":"),allow_nan=False)+"\n")
    return data


def summarize(data):
    print("method error sign | correct wrong null_errors max_wrong_in_128 | same after recalibration")
    for mode in MODES:
        for tag,_,_ in ERRORS:
            for sign in (-1,1):
                rows = [r for r in data if (r["method"],r["error"],r["sign"])==(mode,tag,sign)]
                assert len(rows)==216
                def total(which):
                    a = np.array([[r[which] for r in rows if r["truth"]==t] for t in LABELS])
                    assert a.shape==(3,72,4) and np.all(a.sum(axis=2)==128)
                    t = a.sum(axis=1)
                    worst = max(a[0,:,1].max(),a[1,:,0].max(),a[2,:,:2].sum(axis=1).max())
                    assert t[:,3].sum()==0
                    return t[0,0]+t[1,1], t[0,1]+t[1,0], t[2,:2].sum(), worst
                print(mode, tag, sign, *total("old"), *total("new"))


if __name__=="__main__":
    summarize(run(*map(Path,sys.argv[1:])))
