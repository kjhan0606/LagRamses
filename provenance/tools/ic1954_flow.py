"""How much do external geometry and flow constraints help in synthetic IC 1954?"""
import json
from pathlib import Path
import sys

import numpy as np
from ic1954_beam import check, opposing
from ic1954_class import BAND, LABELS, REPEATS, beams, classify, extract, noise, templates, tests, windows
from ic1954_mock import inject
from ic1954_robust import TRAIN, SNR, threshold, wrong_score

SEED = 19542029
NEW = (("stream", 7., 0.), ("stream", 67., 0.),
       ("stream", 7., 45.), ("stream", 67., 45.),
       ("stream", 7., -45.), ("stream", 67., -45.))
CASES = TRAIN + NEW
METHODS = ("free", "geometry", "sense", "shared", "shared_geometry",
           "flow", "flow_geometry", "flow_sense")
ORDER = ("newton", "qumond", "abstain", "fail")


def plan():
    return dict(seed=SEED, train=TRAIN, test=NEW, snr=SNR, per_train=256, per_test=128,
                methods=METHODS, order=ORDER, units="km/s", reference="first harmonic",
                geometry="Exact centre, axis ratio and position angle. Sense also known in sense arms.",
                shared="Fit one third-harmonic sine and cosine pair across the five rings.",
                flow="Subtract the injected streaming field in projected, intensity-weighted velocity. "
                     "No subtraction of the rising circular profile or the injected force response.",
                test_description="Rising circular profile. Phase at 72 arcsec and signed change "
                     "between 40 and 104 arcsec. Fixed phase outside the two endpoint radii.",
                calibration="Maximum 245th of 256 wrong margins per training cell, by method and footprint.",
                scope="Conditional sensitivities with ideal external information, no measured velocities.")


def projector(d):
    # Columns 0:10 are the radial first harmonic. Sum each of the two
    # third-harmonic blocks over the partition of unity to share a pair.
    a = np.column_stack((d[:, :10], d[:, 10:15].sum(1), d[:, 15:20].sum(1)))
    u, s, _ = np.linalg.svd(a, full_matrices=False)
    assert len(s) == 12 and s[-1] > s[0]*1.e-7
    p = np.eye(len(d)) - u @ u.T
    check(p@a, 0., atol=1.e-13)
    check(p@p, p, atol=1.e-13)
    return p, s[0]/s[-1]


def prepare(base, extra, view, window, previous, *, positions=None):
    keys, correction = [], {}
    w = window[0]

    def annotate(origin, name, sense, xy, q, d, filters):
        keys.append((origin, name, sense))
        filters["shared"] = projector(d)
        if origin != "survey":
            return
        if positions is not None:
            positions[name] = xy, q
        for case in CASES:
            args = case if isinstance(case, tuple) else (case,)
            radial = "flat" if args[0] in ("flat", "flat_stream") else "rising"
            projected = inject(xy, q, *args) - inject(xy, q, radial)
            field = sense*(w @ projected)
            correction[name, sense, case] = field
            if len(args) < 3 or args[2] == 0:
                check(filters["shared"][0] @ opposing(field), 0., atol=5.e-12)
            else:
                assert np.linalg.norm(filters["shared"][0] @ opposing(field)) > 1.e-5
    bank, trials, verified = templates(base, extra, view, window, previous,
                                       scenarios=CASES, annotate=annotate)
    assert verified == 30 and len(set(keys)) == len(keys) == len(bank) == 24
    return bank, keys, correction, trials


def score(key, samples, setup, chol, seed):
    name, sense, case, _ = key
    bank, keys, corr, trials = setup
    flat = trials[name, sense, "flat", "null"]
    sigma = np.median(flat.max(axis=1))/SNR
    rng = np.random.default_rng(seed)
    x = np.concatenate([noise(rng, chol, BAND) for _ in range(REPEATS)])
    v, valid = extract(samples[None] + x*sigma, BAND)
    adjusted = v - corr[name, sense, case][None]
    geometry = [m for k,m in zip(keys,bank) if k[:2]==("survey",name)]
    exact = [m for k,m in zip(keys,bank) if k==("survey",name,sense)]
    assert len(geometry)==2 and len(exact)==1
    out = {}
    for method in METHODS:
        options = exact if method.endswith("sense") else geometry if method.endswith("geometry") else bank
        fit = "shared" if method.startswith("shared") else "first"
        data = adjusted if method.startswith("flow") else v
        out[method] = (*classify(data, options, fit), valid)
    if case in ("rising","flat"):
        for k, alt in (("free","flow"), ("geometry","flow_geometry"), ("sense","flow_sense")):
            for a,b in zip(out[k],out[alt]):
                np.testing.assert_array_equal(a,b)
    return out


def run(base, extra):
    assert __debug__
    tests()
    previous = {(v["window"], v["origin"], v["geometry"], v["grid"], v["case"]):v["velocity"]
                for v in json.loads(Path("sky.json").read_text())["rows"]}
    assert len(previous) == 96
    records, limits = [], []
    for j, (view, window) in enumerate(windows(base).items()):
        setup = prepare(base, extra, view, window, previous)
        trials = setup[-1]
        chol = beams(window[2])
        cut = dict.fromkeys(METHODS, 0.)
        for i, (key, samples) in enumerate(trials.items()):
            if key[2] not in TRAIN:
                continue
            draws = [score(key, samples, setup, chol, [SEED,0,j,i,b]) for b in range(2)]
            for m in METHODS:
                c = threshold(np.concatenate([wrong_score(key[3], data[m]) for data in draws]))
                cut[m] = max(cut[m], c)
                limits.append(dict(view=view, input=key, method=m, limit=c))
        print("cut", view, {k:round(float(v),6) for k,v in cut.items()})
        for i,(key,samples) in enumerate(trials.items()):
            name, sense, case, truth = key
            if case not in NEW:
                continue
            seed = [SEED,1,j,i]
            scored = score(key,samples,setup,chol,seed)
            assigned = {m:np.where(~valid,3,np.where(margin>cut[m],pred,2))
                        for m,(pred,margin,valid) in scored.items()}
            assert all(len(v)==128 for v in assigned.values())
            for m, codes in assigned.items():
                t = np.bincount(4*assigned["free"]+codes, minlength=16).reshape(4,4)
                assert t.sum()==128
                if m=="free":
                    assert np.trace(t)==128
                records.append(dict(view=view, name=name, sense=sense, case=case, truth=truth,
                                    seed=seed, method=m, cutoff=cut[m], transition=t.tolist()))
    assert len(records)==1728 and len(limits)==1152
    Path("comparison.json").write_text(json.dumps(dict(plan=plan(),calibration=limits,records=records),
                                                  separators=(",",":"),allow_nan=False)+"\n")
    return records


def summarize(records):
    print("twist method input newton qumond abstain fail gained lost worst_errors_per_128")
    for group in ("constant","twisted"):
        for method in METHODS:
            for k,truth in enumerate(LABELS):
                cells = [r["transition"] for r in records
                         if r["method"]==method and r["truth"]==truth and
                         (r["case"][2]==0)==(group=="constant")]
                assert len(cells) == (24 if group=="constant" else 48)
                matrix = np.sum(cells, axis=0)
                totals = matrix.sum(axis=0)
                assert totals.sum()==128*len(cells)
                # The intended response for the null is abstention.
                gained, lost = totals[k]-matrix[k,k], matrix[k].sum()-matrix[k,k]
                wrong = [i for i in (0,1) if i!=k]
                worst = np.max(np.sum(cells, axis=1)[:,wrong].sum(axis=1))
                print(group,method,truth,*totals,gained,lost,worst)


if __name__ == "__main__":
    summarize(run(*map(Path, sys.argv[1:])))
