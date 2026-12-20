"""Compare out-of-view predictions using one vector per realization, never one trial per pair."""
import csv
import numpy as np


def write(file, records):
    with open(file+".csv", "x", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)


with np.load("local.npz", allow_pickle=False) as f:
    d, base = f["cube"], f["base"]
    a, b, snrs, angles = (f[k] for k in ("a", "b", "snrs", "angles"))
assert d.shape == (2, 8, 3, 128, 9, 3)
np.testing.assert_array_equal(snrs, [10, 30, 100])
np.testing.assert_array_equal(angles, np.arange(0, 360, 45))
assert np.isfinite(base).all()
choices = {1: "total", 3: "local", 4: "empirical"}
rows, folds, projections, checks = [], [], [], []
for bi in range(2):
    for j, model in choices.items():
        for k in range(3):
            truth = base[bi, :, 2, k]-base[bi, :, j, k]
            proxy = base[bi, :, 6, k]-base[bi, :, j+4, k]
            projections.append(dict(beam=bi+1, model=model, inner=a[k], outer=b[k],
                                    median_true=np.median(truth), min_true=truth.min(), max_true=truth.max(),
                                    median_map=np.median(proxy), min_map=proxy.min(), max_map=proxy.max(),
                                    median_Q=np.median(base[bi, :, 2, k]),
                                    median_other=np.median(base[bi, :, j, k])))
        for si, snr in enumerate(snrs):
            block = d[bi, :, si]
            info = dict(beam=bi+1, model=model, snr=snr)
            records = []
            # The two folds keep diametrically opposite directions together.
            for test_fold in (0, 1):
                test = np.arange(8) % 2 == test_fold
                train = block[~test].reshape(-1, 9, 3)
                train = train[np.isfinite(train[:, [2, j]]).all(axis=(1, 2))]
                assert len(train) > 200
                q, other = train[:, 2], train[:, j]
                cov = (np.cov(q.T)+np.cov(other.T))/2
                mu = (q.mean(axis=0)+other.mean(axis=0))/2
                diff = q.mean(axis=0)-other.mean(axis=0)
                assert np.linalg.eigvalsh(cov).min() > 0
                w = np.linalg.solve(cov, diff)
                # Equal priors and equal costs, no use of the native gas during calibration.
                assert diff@w > 0.
                folds.append(dict(**info, test_mod90=45*test_fold, n=len(train), cond=np.linalg.cond(cov),
                                  separation=np.sqrt(diff@w), w1=w[0], w2=w[1], w3=w[2], threshold=mu@w,
                                  corr12=cov[0,1]/np.sqrt(cov[0,0]*cov[1,1])))
                for ai in np.where(test)[0]:
                    # Require both models to have usable ring ratios for the paired test.
                    z = block[ai]
                    ok = np.isfinite(z[:, [2, j, 6, j+4]]).all(axis=(1, 2))
                    z = z[ok]
                    assert len(z) > 0
                    qmap, omap = z[:, 6], z[:, j+4]
                    def classify(val, method):
                        if method == "direct":
                            return np.sum((val-omap)**2-(val-qmap)**2, axis=1) > 0.
                        return (val-mu)@w > 0.
                    for method in ("direct", "calibrated"):
                        h = classify(z[:, 2], method)
                        f = classify(z[:, j], method)
                        usable = np.isfinite(z[:, 0]).all(axis=1)
                        gc = classify(z[:, 0], method)[usable]
                        records.append(dict(**info, angle=angles[ai], method=method, n=len(z),
                                            true_Q=int(h.sum()), false_Q=int(f.sum()),
                                            balanced=(1+h.mean()-f.mean())/2, gas_n=gc.size, gas_Q=int(gc.sum())))
            checks.extend(records)
            for method in ("direct", "calibrated"):
                sel = [r for r in records if r["method"] == method]
                assert len(sel) == 8 and len(set(r["angle"] for r in sel)) == 8
                n, tp, fp, gn, gp = [sum(r[key] for r in sel)
                                     for key in ("n", "true_Q", "false_Q", "gas_n", "gas_Q")]
                by_angle = np.array([r["balanced"] for r in sel])
                rows.append(dict(**info, method=method, valid=n, fraction_Q=tp/n, fraction_other=1-fp/n,
                                 balanced=(1+(tp-fp)/n)/2, min_angle=min(by_angle), max_angle=max(by_angle),
                                 equal_view_mean=by_angle.mean(), gas_n=gn, gas_Q=gp/gn))
write("scores", rows)
write("views", checks)
write("folds", folds)
write("projection", projections)
print("FIRE_CLASSIFY_VERIFIED")
