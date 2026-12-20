"""Separate rotation-curve shape from streaming in the synthetic IC 1954 test."""
import json
from pathlib import Path
import sys

import numpy as np
from ic1954_class import (BAND, FITS, LABELS, N, REPEATS, SOURCES, beams, classify, counts,
                         extract, noise, templates, tests, windows)

SEED = 19542027
CASES = ("flat", "rising", "flat_stream", "stream")


def score(signal, sigma, chol, seed, bank):
    # Each new generator replays the noise only within a matched four-case set.
    rng = np.random.default_rng(seed)
    x = np.concatenate([noise(rng, chol, BAND) for _ in range(REPEATS)])
    v, valid = extract(signal[None] + sigma*x, BAND)
    return {fit:(*classify(v, bank, fit), valid) for fit in FITS}


def run(base, extra):
    assert __debug__
    tests()
    previous = {(v["window"], v["origin"], v["geometry"], v["grid"], v["case"]):v["velocity"]
                for v in json.loads(Path("sky.json").read_text())["rows"]}
    assert len(previous) == 96
    records, cal = [], []
    for j, (view, window) in enumerate(windows(base).items()):
        bank, trials, verified = templates(base, extra, view, window, previous, scenarios=CASES)
        assert verified == 30
        chol = beams(window[2])
        for snr in (20, 50):
            keys = [(name, sense) for name in SOURCES for sense in (-1, 1)]
            control = {k:trials[k + ("flat", "null")] for k in keys}
            sigma = {k:np.median(control[k].max(axis=1))/snr for k in keys}
            scores = {fit:[] for fit in FITS}
            for i, key in enumerate(keys):
                flat = score(control[key], sigma[key], chol, [SEED, 0, j, snr, i], bank)
                for fit, (_, margin, valid) in flat.items():
                    assert valid.all()
                    scores[fit].extend(margin)
            cut = {}
            for fit, s in scores.items():
                assert len(s) == len(keys)*N*REPEATS
                cut[fit] = max(0., np.quantile(s, .95, method="higher"))
                cal.append(dict(footprint=view, snr=snr, fit=fit, n=len(s), limit=cut[fit]))
            for i, (name, sense) in enumerate(keys):
                for k, truth in enumerate(LABELS):
                    seed = [SEED, 1, j, snr, i, k]
                    std = sigma[name, sense]
                    results = {c:score(trials[name, sense, c, truth], std, chol, seed, bank)
                               for c in CASES}
                    for fit in FITS:
                        # Rows are flat-background classifications, columns are
                        # the alternative classifications for that same noise.
                        codes = {}
                        for case, fits in results.items():
                            pred, margin, ok = fits[fit]
                            codes[case] = np.where(~ok, 3, np.where(margin>cut[fit], pred, 2))
                        for case, code in codes.items():
                            stat = counts(*results[case][fit], cut[fit])
                            table = np.bincount(4*codes["flat"]+code, minlength=16).reshape(4, 4)
                            np.testing.assert_array_equal(table.sum(axis=0), list(stat.values()))
                            if case == "flat":
                                np.testing.assert_array_equal(table, np.diag(np.diag(table)))
                            records.append(dict(footprint=view, snr=snr, fit=fit, scenario=case,
                                truth=truth, geometry=name, sense=sense, seed=seed,
                                sigma=std, limit=cut[fit], counts=stat, transition=table.tolist()))
    assert len(records)==576
    report = dict(records=records, calibration=cal, order=["newton","qumond","abstain","fail"],
                  seed=SEED, n_per_cell=N*REPEATS, matched_across=CASES)
    Path("factor.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    return records


def summarize(rows):
    print("snr fit scenario truth newton qumond abstain fail new_null_errors lost_null_errors")
    stats = {}
    for snr in (20, 50):
        for fit in FITS:
            for case in CASES:
                for truth in LABELS:
                    key = (snr, fit, case, truth)
                    sub = [r for r in rows if (r["snr"], r["fit"], r["scenario"], r["truth"]) == key]
                    assert len(sub) == 12
                    t = np.sum([r["transition"] for r in sub], axis=0)
                    assert t.sum()==1536
                    stats[key] = t.sum(axis=0)
                    print(*key, *stats[key], *( [int(t[2,:2].sum()), int(t[:2,2].sum())]
                                              if truth=="null" else ["-", "-"] ))
                    if snr==50 and truth=="null" and fit=="first":
                        for name in SOURCES:
                            specific = np.sum([r["transition"] for r in sub if r["geometry"]==name],
                                              axis=(0,1))
                            assert specific.sum()==512
                            print("  ", name, *specific)
    return stats


def figure(stats):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size":10, "font.family":"serif", "pdf.fonttype":42,
                         "xtick.direction":"in", "ytick.direction":"in"})
    fig, axs = plt.subplots(1, 2, sharey=True, figsize=(7.1, 3.75), gridspec_kw={"wspace":0})
    fig.subplots_adjust(left=.095,right=.99,top=.98,bottom=.18)
    label = ["Flat","Rising","Flat","Rising"]
    for ax, fit, title in zip(axs, FITS, ("First harmonic","First and third harmonics")):
        ax.set_ylim(0, 119)
        ax.set_xlim(-.5, 3.5)
        ax.set_xticks(range(4), labels=label)
        ax.tick_params(axis="x", labelsize=9)
        ax.set_yticks(range(0, 101, 20))
        ax.tick_params(top=True,right=True)
        ax.text(.5, .98, title, ha="center", va="top", transform=ax.transAxes)
        ax.axvline(1.5, color=".65", lw=.6, ymax=.68)
        ax.grid(axis="y", color=".88", lw=.45)
        ax.set_axisbelow(True)
        for k, (name, tag, color) in enumerate(zip(LABELS,
                ("Newtonian recovered", "QUMOND recovered", "False assignment"),
                ("#176f94", "#c04f16", "#494949"))):
            v = [stats[50,fit,c,name] for c in CASES]
            y = 100*np.array([x[k] if k<2 else sum(x[:2]) for x in v])/1536
            ax.bar(np.arange(4)+(k-1)*.235, y, width=.22, color=color, label=tag)
        ax.text(.25,-.115,"No streaming", ha="center", va="top", transform=ax.transAxes)
        ax.text(.75,-.115,"Streaming", ha="center", va="top", transform=ax.transAxes)
    axs[0].set_ylabel("Fraction of trials (%)")
    axs[1].legend(loc="upper center", bbox_to_anchor=(.5,.89), fontsize=10, frameon=False)
    fig.savefig("classification.pdf")
    fig.savefig("preview.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    figure(summarize(run(*map(Path, sys.argv[1:]))))
