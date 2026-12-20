"""Calibrate against adverse synthetic orientations and test unseen streaming phases."""
from pathlib import Path
import json
import sys
import numpy as np
from ic1954_class import FITS, LABELS, beams, counts, templates, tests, windows
from ic1954_factor import score

SEED = 19542028
TRAIN = ("flat", "rising", "flat_stream", "stream")
NEW = (("flat_stream", 82.), ("stream", 82.), ("flat_stream", 127.), ("stream", 127.))
TEST = TRAIN + NEW
SNR = 50
BLOCKS = 2


def plan():
    return dict(calibration=TRAIN, additional_phases_deg=[82,127], default_phase_deg=37,
                seed=SEED, nominal_snr=SNR, calibration_per_cell=256, tests_per_cell=128,
                rule="Maximum 245th order statistic across simulated cells at fixed footprint "
                     "and fit. Errors include assignments on nulls and choosing the opposite model. "
                     "No observed velocities. Independent noise for all inputs, with one fixed "
                     "noise amplitude per footprint, input geometry and rotation sense.")


def wrong_score(truth, item):
    pred, delta, valid = item
    wrong = np.ones(len(pred), bool) if truth=="null" else pred!=LABELS.index(truth)
    return np.where(wrong & valid, np.maximum(0.,delta), 0.)


def threshold(scores):
    n = len(scores)
    k = int(np.ceil(.95*(n+1)))
    assert n == 256 and k == 245
    return np.sort(scores)[k-1]


def run(base, extra):
    assert __debug__
    tests()
    assert threshold(np.arange(256)) == 244
    test = (np.array([0,1,0]), np.array([1.,2.,3.]), np.array([True,True,False]))
    np.testing.assert_array_equal(wrong_score("null",test), [1,2,0])
    np.testing.assert_array_equal(wrong_score("newton",test), [0,2,0])
    np.testing.assert_array_equal(wrong_score("qumond",test), [1,0,0])
    previous = {(v["window"], v["origin"], v["geometry"], v["grid"], v["case"]):v["velocity"]
                for v in json.loads(Path("sky.json").read_text())["rows"]}
    assert len(previous) == 96
    records, calibration = [], []
    for j, (view, window) in enumerate(windows(base).items()):
        bank, trials, verified = templates(base, extra, view, window, previous, scenarios=TEST)
        assert verified == 30
        chol = beams(window[2])
        def samples(key, seed):
            signal = trials[key]
            flat = trials[key[:2]+("flat","null")]
            sigma = np.median(flat.max(axis=1))/SNR
            return score(signal, sigma, chol, seed, bank)
        cutoff = {fit:0. for fit in FITS}
        for i, key in enumerate(trials):
            name, sense, case, truth = key
            if case not in TRAIN:
                continue
            draws = [samples(key,[SEED,0,j,i,b]) for b in range(BLOCKS)]
            for fit in FITS:
                s = np.concatenate([wrong_score(truth,x[fit]) for x in draws])
                limit = threshold(s)
                cutoff[fit] = max(cutoff[fit], limit)
                calibration.append(dict(footprint=view, geometry=name, sense=sense, case=case,
                                        truth=truth, fit=fit, limit=limit))
        print("limits",view,cutoff)
        for i, key in enumerate(trials):
            name, sense, case, truth = key
            seed = [SEED,1,j,i]
            out = samples(key, seed)
            for fit, item in out.items():
                c = counts(*item, cutoff[fit])
                assert sum(c.values())==128
                records.append(dict(footprint=view,geometry=name,sense=sense,case=case,
                                    trial=TEST.index(case),truth=truth,fit=fit,seed=seed,
                                    limit=cutoff[fit],counts=c))
    assert len(calibration)==288 and len(records)==576
    print("fit case input newton qumond abstain fail max_errors_per_128")
    for fit in FITS:
        for t, case in enumerate(TEST):
            for truth in LABELS:
                rows = [r["counts"] for r in records if (r["fit"],r["trial"],r["truth"])==(fit,t,truth)]
                assert len(rows)==12
                totals = [sum(row[k] for row in rows) for k in ("newton","qumond","abstain","fail")]
                maximum = max(sum(row[k] for k in LABELS[:2] if k!=truth) for row in rows)
                assert sum(totals)==1536
                print(fit, str(case).replace(" ",""), truth, *totals, maximum)
    Path("robust.json").write_text(json.dumps(dict(plan=plan(),records=records,calibration=calibration),
                                               indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
