"""Compare the shape of the cross-model gas density difference before and after evolution."""
import json
from pathlib import Path
import sys

import numpy as np


def measure(folder):
    meta = json.loads((folder / "growth.json").read_text())
    data = np.genfromtxt(folder / "cells.csv", delimiter=",", names=True)
    xyz = np.column_stack([data[k] for k in ("ix", "iy", "iz")])
    if len(np.unique(xyz, axis=0)) != len(data) or len(data) != meta["cells"]:
        raise ValueError("Expected one density per traced cell")
    for model in ("l", "q"):
        for epoch in ("initial", "final"):
            density = data[f"{model}_{epoch}"]
            if not np.all(np.isfinite(density) & (density > 0)):
                raise ValueError("Invalid gas density")
            np.testing.assert_allclose(density.mean(), meta["models"][model][f"{epoch}_density_over_mean"],
                                       rtol=3e-13, atol=0)
    # Density is in units of each model's own mean cosmic gas density.
    initial = data["l_initial"] - data["q_initial"]
    final = data["l_final"] - data["q_final"]
    x = initial - initial.mean()
    y = final - final.mean()
    dx = y - x
    var_x = np.mean(x*x)
    var_y = np.mean(y*y)
    if min(var_x, var_y) <= 0:
        raise ValueError("No spatial density contrast")
    cov = np.mean(x*dx)
    var_dx = np.mean(dx*dx)
    np.testing.assert_allclose(var_y, var_x + 2*cov + var_dx, rtol=1e-12, atol=0)
    # Fit an intercept and one amplitude to the archived finite-volume fields.
    slope = np.mean(x*y) / var_x
    residual = y - slope*x
    var_residual = np.mean(residual*residual)
    np.testing.assert_allclose(var_y, slope*slope*var_x + var_residual, rtol=1e-12, atol=0)
    return dict(sample=meta["sample"], cells=len(data), redshift=meta["redshift"],
                initial_mean_gap=initial.mean(), final_mean_gap=final.mean(),
                initial_rms_centered=np.sqrt(var_x), final_rms_centered=np.sqrt(var_y),
                change_rms_centered=np.sqrt(var_dx), twice_covariance=2*cov,
                fitted_initial_amplitude=slope, residual_rms=np.sqrt(var_residual),
                residual_variance_fraction=var_residual/var_y)


if __name__ == "__main__":
    print(json.dumps(measure(Path(sys.argv[1])), indent=2, allow_nan=False))
