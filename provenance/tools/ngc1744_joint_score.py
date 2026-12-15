"""Exploratory comparison against both nominal NFW and the local empirical RAR."""
import csv
import json
from pathlib import Path

import numpy as np

from ngc1744_beam_null import RADII, contrast_weights
from ngc1744_centres import CASES
from ngc1744_grid_transfer import index
from ngc1744_sky import SETTINGS
from ngc1744_sky_margin import MORPHS, margin


MODELS = ("qumond", "control", "empirical")


def test_score(values, weights, cut):
    """Keep the score and aperture list fixed, including zero-weight triplets."""
    if values.ndim != 4 or values.shape[1:] != (3, 2, len(weights)) or not len(values):
        raise ValueError("Expected scenarios, models, velocity and sign, and triplets")
    if not np.isfinite(values).all():
        return dict(status="missing_projection")
    scores = values[:, :, 0]@weights
    sides = values[:, :, 1].mean(axis=-1)
    q = scores[:, 0].min()
    nfw, empirical = scores[:, 1:].max(axis=0)
    speed = sides.min()
    diff = min(q-cut, cut-nfw, cut-empirical)
    return dict(status="preserved" if min(diff, speed) > 1.e-9 else "abstain",
                min_rotation_kms=float(speed), q_min_kms=float(q), nfw_max_kms=float(nfw),
                empirical_max_kms=float(empirical), signed_clearance_kms=float(diff),
                signed_error_limit_kms=float(min(speed/2, diff)), scores_kms=scores.tolist())


def optimize(base, radial, reference):
    if base.shape != (24, 3, 2, len(radial)) or not len(radial) or not np.isfinite(base).all():
        raise ValueError("Expected complete original support without reselection")
    # First check the previous objective on exactly the original samples.
    q, nfw, scalar = base[:, :, 0].transpose(1, 0, 2)
    original = margin(q, nfw, radial)
    for k in ("triplet_weights", "qumond_above_kms", "gap_lower_kms"):
        np.testing.assert_allclose(original[k], reference[k], atol=1.e-9, rtol=1.e-9)
    old = test_score(base, np.asarray(original["triplet_weights"]), original["qumond_above_kms"])
    fit = margin(q, np.vstack((nfw, scalar)), radial)
    if not 0 <= fit["gap_lower_kms"] <= fit["gap_upper_kms"]+1.e-8 <= original["gap_upper_kms"]+2.e-8:
        raise ArithmeticError("Inconsistent nested score bounds")
    if fit["status"] == "abstain":
        return dict(original=old, joint=fit)
    competitor = fit.pop("limiting_nfw")
    fit["limiting_control"] = "empirical" if competitor >= 24 else "nfw"
    fit["limiting_index"] = competitor % 24
    w = np.asarray(fit["triplet_weights"])
    if 2*np.linalg.norm(w@radial, 1) > 1.+1.e-10:
        raise ArithmeticError("Excess sample response")
    check = test_score(base, w, fit["qumond_above_kms"])
    np.testing.assert_allclose(2*check["signed_clearance_kms"], fit["gap_lower_kms"], atol=1.e-9, rtol=0.)
    return dict(original=old, joint=fit, baseline=check)


def collect(tables, morph, selected):
    records = []
    for table in tables:
        for case in CASES:
            rows = [table[morph, tuple(t), case] for t in selected]
            records.append([[[float(row[m+suffix]) if row[m+suffix] else np.nan for row in rows]
                             for suffix in ("_smoothed_los_kms", "_side_difference_kms")] for m in MODELS])
    return np.array(records)


def compare(sky, grid):
    def read(path):
        with path.open(newline="") as stream:
            table = index(csv.DictReader(stream))
        if len(table) != 72:
            raise ValueError("Incomplete beam table")
        return table

    nominal = [read(sky/name/"beam_cases.csv") for name in SETTINGS]
    extra = {k:read(grid/k/"beam_cases.csv") for k in ("fine", "wide")}
    reference = json.loads((sky/"los_margin.json").read_text())
    labels = [name+"/"+case for name in SETTINGS for case in CASES]
    if reference["scenarios"] != labels:
        raise ValueError("Wrong photometric order")
    np.testing.assert_array_equal(reference["radii_kpc"], RADII)
    idx, coeff = contrast_weights(np.log10(RADII), 2)
    op = np.zeros((len(idx), len(RADII)))
    op[np.arange(len(idx))[:, None], idx] = coeff
    keys = [tuple(RADII[i]) for i in idx]
    out = dict(scenarios=labels, grid_cases=list(CASES), score_columns=["qumond", "nfw", "empirical"])
    for morph in MORPHS:
        ref = reference[morph]
        selected = ref["triplets_kpc"]
        keep = [keys.index(tuple(t)) for t in selected]
        values = collect(nominal, morph, keys)
        valid = np.isfinite(values[:, :2]).all(axis=(0, 1, 2))
        np.testing.assert_array_equal(keep, np.flatnonzero(valid))
        result = optimize(values[..., keep], op[keep], ref)
        result["triplets_kpc"] = selected
        fit = result["joint"]
        if "triplet_weights" in fit:
            for name, table in extra.items():
                # Reuse the base-grid weights and threshold for each frozen transfer.
                result[name] = test_score(collect([table], morph, selected),
                                          np.asarray(fit["triplet_weights"]), fit["qumond_above_kms"])
        out[morph] = result
    return out


if __name__ == "__main__":
    import sys
    print(json.dumps(compare(*map(Path, sys.argv[1:])), indent=2, allow_nan=False))
