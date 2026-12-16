"""Measure within-run Group 434 QUMOND density-mode growth from steps 8 to 24."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfftn

from g434_matched_density import snapshot_density
from lcdm_g434_mode_pairs import BOX, EDGES, N, metrics, parent_modes


def report(early_path, late_path):
    mask, weights, radius, k, _ = parent_modes()
    modes = []
    metadata = []
    for snapshot in (early_path, late_path):
        contrast, header = snapshot_density(snapshot)
        modes.append(rfftn(contrast, workers=1)[mask] / N**3)
        metadata.append(header)
        del contrast
    early, late = metadata
    shared = ("omega_m", "omega_b", "boxlen_ini", "h0")
    np.testing.assert_allclose([early[k] for k in shared],
                               [late[k] for k in shared], rtol=1.e-12, atol=0)
    if not 0 < early["aexp"] < late["aexp"] < 1:
        raise ValueError("The checkpoint scale factors are out of order")
    np.testing.assert_allclose(early["boxlen_ini"], BOX, rtol=2.e-6, atol=0)

    rows = []
    for lower, upper in zip(EDGES[:-1], EDGES[1:], strict=True):
        shell = (lower <= radius) & (radius < upper)
        w = weights[shell]
        start, end = (field[shell] for field in modes)
        rows.append(dict(mode_radius=[int(lower), int(upper)], full_modes=int(w.sum()),
                         mean_k_h_mpc=float(np.average(k[shell], weights=w)),
                         early_delta_variance=float(np.sum(w * abs(start)**2)),
                         late_delta_variance=float(np.sum(w * abs(end)**2)),
                         **metrics(end, start, w)))
    return dict(grid=N, early=early, late=late, shells=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("early", "late", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    data = report(args.early, args.late)
    with args.output.open("x") as out:
        json.dump(data, out, indent=2, allow_nan=False)
        out.write("\n")
