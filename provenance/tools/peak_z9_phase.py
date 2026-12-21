"""Compare phases of independent gas-density modes across gravity models and time."""
import csv
from pathlib import Path

import numpy as np
from scipy.fft import rfftn

from g434_matched_density import grafic_density, snapshot_density
from peak_parent_spectra import L, N


def measure(x, y):
    ax, ay = abs(x), abs(y)
    valid = (ax > 0) & (ay > 0)
    if not np.any(valid):
        raise ValueError("Band has no modes with defined phases")
    correlation = np.vdot(x, y).real / (np.linalg.norm(x) * np.linalg.norm(y))
    phase_cos = ((x[valid] / ax[valid]).conj() * (y[valid] / ay[valid])).real
    # Check sensitivity to weak modes by requiring both amplitudes above
    # their respective within-band lower quartiles.
    strong = (ax[valid] > np.quantile(ax, .25)) & (ay[valid] > np.quantile(ay, .25))
    if not strong.any() or not np.isfinite(phase_cos).all() or abs(phase_cos).max() > 1 + 1.e-12:
        raise ValueError("Invalid phase measurement")
    return dict(correlation=correlation, phase_cos=phase_cos.mean(),
                double_phase_cos=(2 * phase_cos**2 - 1).mean(), strong_phase_cos=phase_cos[strong].mean(),
                strong_double_phase_cos=(2 * phase_cos[strong]**2 - 1).mean(),
                defined=int(valid.sum()), strong=int(strong.sum()))


def main():
    with open("reference.csv") as stream:
        references = list(csv.DictReader(stream))
    # Exactly one mode from each conjugate pair, zero and Nyquist excluded.
    grid = np.arange(-31, 32)
    i, j, k = np.meshgrid(grid, grid, np.arange(32), indexing="ij")
    radius2 = i*i + j*j + k*k
    mask = (radius2 < 32**2) & ((k > 0) | ((k == 0) & ((j > 0) | ((j == 0) & (i > 0)))))
    index = (i[mask] % N, j[mask] % N, k[mask])
    radius2 = radius2[mask]
    bands = [(1, 4), (4, 8), (8, 16), (16, 32)]
    fields = {}
    for model in ("l", "q"):
        root = Path(model)
        for t, reader, path in [(0, grafic_density, root / "ic8/ic_deltab"),
                                (2, snapshot_density, root / "output_00001/data_00001.h5")]:
            field, meta = reader(path)
            if t == 0:
                np.testing.assert_allclose(meta["cell_mpc"] * N * meta["h0"] / 100, L, rtol=1.e-6)
            modes = rfftn(field, workers=1)[index] / N**3
            fields[model, t] = modes
            for lo, hi in bands:
                use = (radius2 >= lo**2) & (radius2 < hi**2)
                ref, = (r for r in references if (r["model"], r["field"], int(r["epoch"]), int(r["n_min"]),
                                                  int(r["n_stop"])) == (model, "delta", t, lo, hi))
                assert 2 * int(use.sum()) == int(ref["modes"])
                np.testing.assert_allclose(meta["aexp"], float(ref["a"]), rtol=3.e-7, atol=0)
                np.testing.assert_allclose(np.sqrt(2)*np.linalg.norm(modes[use]), float(ref["rms"]),
                                           rtol=2.e-9, atol=0)
    rows = []
    for lo, hi in bands:
        use = (radius2 >= lo**2) & (radius2 < hi**2)
        for name, a, b in [("initial_models", ("l", 0), ("q", 0)), ("final_models", ("l", 2), ("q", 2)),
                           ("lcdm_time", ("l", 0), ("l", 2)), ("qumond_time", ("q", 0), ("q", 2))]:
            rows.append(dict(pair=name, lo=lo, hi=hi, independent=int(use.sum()),
                             **measure(fields[a][use], fields[b][use])))
    with open("phase.csv", "x", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
