"""Conditional recovery of angular gravity templates from IC 1954 mock spectra."""
import json
from pathlib import Path
import sys

import numpy as np

from ic1954_beam import (RATE, archive, axes, check, design, opposing, polar_grid,
                         regress, response, sample_los)
from ic1954_mock import N, beams, extract, inject, noise, profiles
from ic1954_sky import get, windows

LABELS = ("newton", "qumond", "null")
FITS = ("first", "first_third")
SOURCES = ("hi_geometry", "inner_hi", "infrared_geometry")
SEED = 19542026
REPEATS = 2
BAND = np.arange(-256.,257.,4.)


def plan():
    # The calibration uses flat nulls only, with the truth labels hidden from
    # the ranking. Leave each streamed null for the out-of-family stress test.
    return dict(seed=SEED, channels_kms=[-256, 256, 4], spectra_per_cell=REPEATS*N, snr=[20, 50], sources=SOURCES,
                injection_grid=256, fit_grid=512, duration_myr=25,
                origin="survey", senses=[-1, 1], truth=LABELS, fits=FITS,
                scenarios=["flat", "stream"],
                calibration="95th percentile (higher) of positive best-model margin, "
                            "pooled flat nulls, separately for footprint, S/N and fit",
                rule="Minimum equal-weight rms over orientations, centres and senses. "
                     "Accept only above the calibrated margin against both alternatives.",
                units="sky km/s", scope="Synthetic spectra with normalized beam weights. "
                    "Newtonian baryons plus a centred spherical halo share the same prescribed "
                    "circular background with QUMOND. No measured kinematics.")


def templates(base, extra, footprint, window, previous, *, scenarios=("flat", "stream"), annotate=None):
    w, keep, ref, _ = window
    bank, injections = [], {}
    verified = 0
    for folder, file, count in ((base, "light.json", 8), (extra, "cross.json", 16)):
        geometries = json.loads(Path(file).read_text())[0]["geometries"]
        refs = archive(folder/"radial_samples.csv", count=count, require_coverage=folder==base)
        for (origin, name, n), samples in refs.items():
            if n == 256 and (origin != "survey" or name not in SOURCES):
                continue
            p = get(folder, origin, name)
            np.testing.assert_array_equal(p["intensity"], ref["intensity"])
            np.testing.assert_array_equal(p["beam"], ref["beam"])
            xy = p["xy_arcsec"][:, keep].T
            q = geometries[name]["q"]
            check(p["rotation"], np.diag([1.,1/q]) @ axes(geometries[name]["pa_deg"]), atol=1e-12)
            d = opposing(w @ design(xy))
            filters = regress(d)
            fields = np.load(folder/"maps"/f"{origin}_{name}_{n}.npy")
            # Reuse the signed force sampler for each model minus a zero field.
            modes = {}
            for k, model in enumerate(LABELS[:2]):
                pair = np.stack([np.zeros_like(fields[k]), fields[k]])
                test = dict(newton=np.zeros_like(samples[model]), qumond=samples[model])
                r, phi, modes[model] = polar_grid(pair, p["scale"], .5, 512, test, extent=200., recenter=True)
            for sense in (-1, 1):
                omega = sense*120*RATE/(r*p["scale"])
                sky = {}
                for model, coeff in modes.items():
                    uv = np.fft.irfft(response(coeff, omega, omega, 25), n=len(phi), axis=1,
                                      norm="forward")
                    velocity = np.sqrt(1-q*q)*(uv[..., 0]*np.sin(phi)+uv[..., 1]*np.cos(phi))
                    sky[model] = sample_los(velocity, xy, .5)
                sky["null"] = np.zeros(len(xy))
                projected = {k:opposing(w @ v) for k, v in sky.items()}
                key = (footprint, origin, name, n, f"{sense*120:+d}_25")
                check(projected["qumond"]-projected["newton"], previous[key], atol=2.e-11, rtol=0)
                verified += 1
                if n == 512:
                    if annotate is not None:
                        annotate(origin, name, sense, xy, q, d, filters)
                    bank.append((filters, projected))
                else:
                    for scenario in scenarios:
                        args = scenario if isinstance(scenario, tuple) else (scenario,)
                        background = sense*inject(xy, q, *args)
                        for model in LABELS:
                            spec = profiles(w, background+sky[model], BAND)
                            injections[name, sense, scenario, model] = spec
    assert len(bank) == 24 and len(injections) == 18*len(scenarios) and verified == 30
    return bank, injections, verified


def classify(v, bank, fit):
    # A free first harmonic absorbs any flat background and either rotation sense.
    # The sense still matters for the perturbed template through the response.
    y = opposing(v.T)
    best = np.full((len(LABELS), len(v)), np.inf)
    for filters, projected in bank:
        p = filters[fit][0]
        data = p @ y
        for k, model in enumerate(LABELS):
            residual = data - (p @ projected[model])[:, None]
            best[k] = np.minimum(best[k], np.sqrt(np.mean(residual**2, axis=0)))
    assert np.isfinite(best).all()
    # Positive margin requires beating both the other model and the null.
    margin = np.minimum(np.maximum(best[0], best[1]), best[2]) - np.min(best[:2], axis=0)
    return np.argmin(best[:2], axis=0), margin.ravel()


def counts(pred, margin, valid, threshold):
    keep = valid & (margin > threshold)
    result = {m:int(np.count_nonzero(keep & (pred == k))) for k,m in enumerate(LABELS[:2])}
    result["abstain"] = int(np.count_nonzero(valid & ~keep))
    result["fail"] = int(np.count_nonzero(~valid))
    assert sum(result.values()) == len(valid)
    return result


def simulate(signal, snr, chol, seed):
    rng = np.random.default_rng(seed)
    sigma = np.median(signal.max(axis=1))/snr
    samples = np.concatenate([noise(rng, chol, BAND) for _ in range(REPEATS)])
    return extract(signal[None] + sigma*samples, BAND)


def tests():
    # Orthogonal templates and a tie on identical spectra.
    a = np.eye(45)
    null = np.zeros(45)
    proj = dict(newton=a[0], qumond=a[1], null=null)
    v = np.stack([a[0], a[1], null, (a[0]+a[1])/2, a[0]])
    pred, delta = classify(np.hstack([v, -v]), [({"first":(a, 1)},proj)], "first")
    check(delta, np.array([1, 1, -1, 0, 1])/np.sqrt(45), atol=1.e-14)
    c = counts(pred, delta, np.arange(5)<4, 0.)
    assert c == dict(newton=1, qumond=1, abstain=2, fail=1)
    assert counts(pred, delta, np.ones(5, bool), delta[0])["abstain"] == 5


def main(base, extra):
    assert __debug__
    tests()
    previous = {(v["window"], v["origin"], v["geometry"], v["grid"], v["case"]):v["velocity"]
                for v in json.loads(Path("sky.json").read_text())["rows"]}
    assert len(previous) == 96
    records = []
    calibration = []
    checks = 0
    for j, (view, window) in enumerate(windows(base).items()):
        bank, trials, verified = templates(base, extra, view, window, previous)
        checks += verified
        chol = beams(window[2])
        for snr in plan()["snr"]:
            scores = {fit:[] for fit in FITS}
            for i, ((name, sense, scenario, truth), signal) in enumerate(trials.items()):
                if scenario != "flat" or truth != "null":
                    continue
                v, valid = simulate(signal, snr, chol, [SEED, 0, j, snr, i])
                assert valid.all()
                for fit in FITS:
                    scores[fit].extend(classify(v, bank, fit)[1])
            cut = {}
            for fit, s in scores.items():
                assert len(s) == 6*N*REPEATS
                cut[fit] = max(0., np.quantile(s, .95, method="higher"))
                calibration.append(dict(footprint=view, snr=snr, fit=fit, n=len(s), limit=cut[fit]))
            for i, ((name, sense, scenario, truth), signal) in enumerate(trials.items()):
                seed = [SEED, 1, j, snr, i]
                v, valid = simulate(signal, snr, chol, seed)
                for fit in FITS:
                    pred, delta = classify(v, bank, fit)
                    result = counts(pred, delta, valid, cut[fit])
                    records.append(dict(footprint=view, snr=snr, fit=fit, origin="survey",
                                        scenario=scenario, truth=truth, geometry=name, sense=sense,
                                        seed=seed, limit=cut[fit], n=len(v), counts=result,
                                        zero_limit=counts(pred, delta, valid, 0.)))
    assert checks == 60 and len(records) == 288
    print("previous velocity vectors reproduced", checks)
    print("scenario snr fit truth newton qumond abstain failed total")
    for scenario in plan()["scenarios"]:
        for snr in plan()["snr"]:
            for fit in FITS:
                for truth in LABELS:
                    rows = [r for r in records if (r["scenario"], r["snr"], r["fit"], r["truth"])
                            == (scenario, snr, fit, truth)]
                    assert len(rows) == 12
                    total = [sum(r["counts"][k] for r in rows) for k in ("newton","qumond","abstain","fail")]
                    assert sum(total) == 12*N*REPEATS
                    print(scenario, snr, fit, truth, *total, sum(total))
    Path("recovery.json").write_text(json.dumps(dict(plan=plan(), records=records, verified=checks,
        calibration=calibration), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
