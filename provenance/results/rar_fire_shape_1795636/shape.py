"""Blind J124433 test with fixed signal norm or fixed radial profile."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp


def read(file):
    with open(file) as f:
        return list(csv.DictReader(f))


def write(file, rows):
    with open(file, "x") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        for row in rows:
            assert all(np.isfinite(v) for v in row.values() if not isinstance(v, str))
            out.writerow(row)


def controls(z):
    v = np.load("weights.npz", allow_pickle=False)["velocity"]
    assert v.shape == (103,) and abs(v.sum()) < 1.e-10
    names = {r["field_id"]: r["name"] for r in read("placements.csv")}
    covs, windows = {}, {}
    for key in sorted(z.files):
        if not key.startswith("control_"):
            continue
        name = names[key.split("_")[1]]
        a = z[key]
        a = a - a.mean(axis=1, keepdims=True)
        n = a.shape[1]
        matrix = np.zeros((3, 3))
        for k in range(3):
            lag = np.einsum("pti,ptj->ij", a[:, :n-k], a[:, k:]) / (len(a)*(n-k))
            matrix += (lag if k == 0 else lag + lag.T) * (v[:len(v)-k] @ v[k:])
        covs[name] = matrix
        if n >= len(v):
            w = np.lib.stride_tricks.sliding_window_view(a, len(v), axis=1) @ v
            windows[name] = w.reshape(-1, 3)
    assert len(covs) == 6 and len(windows) == 3
    prior = json.loads(Path("summary.json").read_text())
    np.testing.assert_allclose(np.mean(list(covs.values()), axis=0), prior["centered"]["2"]["cov"])
    direct = np.mean([w.T @ w / len(w) for w in windows.values()], axis=0)
    np.testing.assert_allclose(direct, prior["window"]["103"]["direct"]["cov"])
    return covs, windows


def score(signals, ref, test, error, sign):
    # Rely on equal template counts. Model-independent terms cancel.
    train = signals[:, ref]
    norms = -.5 * np.sum(train**2, axis=2)
    out = {}
    for i, model in enumerate(("Q", "halo")):
        y = signals[i, test] * sign[:, None] + error
        ll = []
        for j in range(2):
            cross = y @ train[j].T
            ll.append(logsumexp(norms[j] + np.logaddexp(cross, -cross), axis=1))
        margin = ll[i] - ll[1-i]
        assert np.isfinite(margin).all()
        out[model+"_correct"] = (margin > 0).mean() + .5*(margin == 0).mean()
        out[model+"_strong_correct"] = (margin >= np.log(10.)).mean()
        out[model+"_strong_wrong"] = (margin <= -np.log(10.)).mean()
    out["balanced"] = (out["Q_correct"] + out["halo_correct"])/2
    return out


def main():
    z = np.load("observed.npz", allow_pickle=False)
    covs, windows = controls(z)
    prior = read("sensitivity.csv")
    rng = np.random.default_rng(20261220)
    rng.choice([7., 10., 13.], 4096)
    rng.normal(0., 5., 4096)
    sorting = rng.permutation(4096)
    gaussian = rng.normal(size=(1024, 3))
    sign = rng.choice([-1., 1.], 1024)
    rows, geometry, folds = [], [], []
    for field in ["pooled", *windows]:
        # Each empirical test field is absent from its covariance estimate.
        include = [t for t in covs if t != field]
        cov = np.mean([covs[t] for t in include], axis=0)
        chol = np.linalg.cholesky(cov)
        def whiten(x):
            return np.linalg.solve(chol, x.reshape(-1, 3).T).T.reshape(x.shape)
        errors = {"gaussian": gaussian}
        if field != "pooled":
            w = windows[field]
            # Equally frequent use (up to one draw) of overlapping windows.
            order = rng.permutation(np.arange(len(sign)) % len(w))
            errors["control"] = whiten(w[order])
            folds.append(dict(field=field, train_fields=len(include), windows=len(w),
                              **{"fit_rms_"+str(j): x for j, x in enumerate(np.sqrt(cov.diagonal()))},
                              **{"sky_rms_"+str(j): x for j, x in enumerate(np.sqrt(np.mean(w*w, axis=0))) }))
        for halo in ("NFW", "m11i", "m11e"):
            ref, test = np.split(z[halo+"_positions"], 2)
            assert len(np.unique(np.r_[ref, test])) == 2048
            common = z[halo+"_common"]
            np.testing.assert_array_equal(common[np.r_[ref, test]], sorting[np.isin(sorting, common)][:2048])
            pair = whiten(z[halo+"_pair"])
            lengths = np.linalg.norm(pair, axis=2, keepdims=True)
            assert lengths.min() > 0
            unit = pair / lengths
            scale = float(np.median(lengths[:, ref]))
            axis = unit[:, ref].mean(axis=(0, 1))
            axis /= np.linalg.norm(axis)
            fixed_amp = scale * unit
            fixed_shape = lengths * axis
            np.testing.assert_allclose(np.linalg.norm(fixed_amp, axis=2), scale)
            np.testing.assert_allclose(np.linalg.norm(fixed_shape, axis=2), lengths[:, :, 0])
            # Paired squared separation = norm difference squared + angular term.
            d2 = np.sum((pair[0, test] - pair[1, test])**2, axis=1)
            radial = (lengths[0, test, 0] - lengths[1, test, 0])**2
            angular = np.prod(lengths[:, test, 0], axis=0)*np.sum((unit[0, test]-unit[1, test])**2, axis=1)
            np.testing.assert_allclose(radial+angular, d2, rtol=1.e-10, atol=1.e-12)
            geometry.append(dict(field=field, halo=halo, reference_snr=scale,
                                 amplitude_fraction=radial.sum()/d2.sum(),
                                 shape_fraction=angular.sum()/d2.sum()))
            for mode, signals in (("original", pair), ("same_norm", fixed_amp), ("same_profile", fixed_shape)):
                for kind, eps in errors.items():
                    perf = score(signals, ref, test, eps, sign)
                    if field == "pooled" and mode == "original":
                        r, = [t for t in prior if t["halo"] == halo and t["rings"] == "3"
                              and t["scenario"] == "centered_2"]
                        for k, x in perf.items():
                            np.testing.assert_allclose(x, float(r[k]), rtol=0, atol=1.e-12)
                    rows.append(dict(field=field, halo=halo, mode=mode, noise=kind, **perf))
        print(field, "verified", flush=True)
    write("geometry.csv", geometry)
    write("rates.csv", rows)
    write("folds.csv", folds)


if __name__ == "__main__":
    main()
