"""Verify signs in the compact arrays. No raw simulations or field solves are required."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
NATIVE = HERE.parent / "g451_plane_scan_1924027" / "measured"
LABELS = ["newtonian_gas_and_cdm", "newtonian_lcdm_gas", "qumond_lcdm_gas",
          "newtonian_qumond_gas", "qumond_qumond_gas"]
TESTS = {"models": (0, 4), "remove_cdm": (0, 1), "law_l": (1, 2),
         "law_q": (3, 4), "gas_newton": (1, 3), "gas_qumond": (2, 4)}


def check(values, weights, report):
    """Use extrema over meshes and azimuth subsets to test sign stability."""
    if not np.isfinite(values).all() or not np.isfinite(weights).all():
        raise ValueError("Invalid ring statistics")
    assert (weights > 0).all()
    np.testing.assert_allclose(sum(weights), 1., atol=3.e-14, rtol=0.)
    fine = np.sign(values[1, :, :, 0])
    coarse = np.sign(values[0, :, :, 0])
    low = np.sign(values.min(axis=(0, 3)))
    high = np.sign(values.max(axis=(0, 3)))
    def fraction(mask):
        return weights[mask].sum()
    for key, (i, j) in TESTS.items():
        x, y = fine[i], fine[j]
        different = x*y < 0
        stable = (low[i] == high[i]) & (low[j] == high[j])
        expected = {"in_in": (x == 1) & (y == 1), "in_out": (x == 1) & (y == -1),
                    "out_out": (x == -1) & (y == -1), "out_in": (x == -1) & (y == 1),
                    "zero": x*y == 0, "coarse_opposite": coarse[i]*coarse[j] < 0,
                    "fine_opposite": different, "stable_opposite": stable & different,
                    "unstable": ~stable,
                    "mesh_disagreement": (x != coarse[i]) | (y != coarse[j])}
        assert set(expected) == set(report[key])
        np.testing.assert_allclose([fraction(m) for m in expected.values()],
                                   [report[key][k] for k in expected], atol=2.e-14, rtol=0.)
    # A strong condition on every mesh and both azimuth subsets. The two
    # laws must agree for each fixed source, and CDM removal cannot flip
    # the Lambda CDM sign. No zero-valued median qualifies.
    fixed = (low == high).all(axis=0)
    by_source = ((fine[0] == fine[1]) & (fine[1] == fine[2]) &
                 (fine[3] == fine[4]) & (fine[1]*fine[3] < 0))
    return fixed & by_source


def verify(root, stage, writer):
    data = json.loads((root/stage/"fractions.json").read_text())
    assert data["stage"] == stage and len(data["rows"]) == 12
    keyed = {(row["centre"], row["radius_kpc"], row["planes"]): row["comparisons"]
             for row in data["rows"]}
    with np.load(root/stage/"medians.npz", allow_pickle=False) as f, \
            np.load(NATIVE/stage/"samples.npz", allow_pickle=False) as native:
        values, weights = f["m_s2"], f["weights"]
        old = native["acceleration_m_s2"]
        assert values.shape == (2, 2, 5, 3, 722, 3) and native["resolved"].all()
        np.testing.assert_array_equal(f["meshes"], [256, 512])
        np.testing.assert_array_equal(f["fields"], LABELS)
        np.testing.assert_array_equal(f["radii"], [8, 12, 16])
        np.testing.assert_array_equal(weights, native["weights"])
        for k, centre in enumerate(("l","q")):
            for i, r in enumerate(f["radii"]):
                for n, cut in ((144, slice(2, 146)), (576, slice(146, 722))):
                    v, w = values[:, k, :, i, cut], weights[cut]
                    report = keyed[centre, r, n]
                    source = check(v, w, report)
                    same = (np.sign(old[:, k, i, cut, 0]) ==
                            np.sign(v[1, [0, 4], :, 0])).all(axis=0)
                    row = [stage, centre, int(r), n]
                    row.extend(f"{report[key]['fine_opposite']:.8f}" for key in TESTS)
                    row.extend(f"{x:.8f}" for x in (w[source].sum(), w[same].sum(),
                                                     w[source & same].sum()))
                    writer.writerow(row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["stage", "centre", "radius_kpc", "normals", *TESTS,
                     "stable_by_source", "native_agreement", "stable_by_source_and_native"])
    for stage in ("step621", "z39"):
        verify(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE/"measured", stage, writer)
