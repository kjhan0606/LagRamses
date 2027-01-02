"""Check the archived spin-plane medians. Supply ratios.json to check angular percentiles."""
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REFS = {"step621": "g451_parent_cdm_1917118/parent_cdm.json",
        "z39": "g451_field_terms_1923860/fields.json"}


def check_ratio(row, data):
    cut = slice(2, 146) if row["normals"] == 144 else slice(146, 722)
    w = data["weights"][cut]
    i = [8, 12, 16].index(row["radius_kpc"])
    val = data["m_s2"][:, 0, :3, i, cut, :]
    between = (val[:, 1] > 0) & (val[:, 2] > val[:, 1]) & (val[:, 2] < val[:, 0])
    np.testing.assert_allclose(w @ between.all(axis=(0, 2)), row["between_baryons_and_total"],
                               rtol=0., atol=1.e-14)
    for j, grid in enumerate(("256", "512")):
        ok = val[j, :, :, 0].min(axis=0) > 0
        ratios = val[j, 2, ok, 0] / val[j, 0, ok, 0]
        q = row[grid]["modified_over_total"]
        assert len(q) == 3
        for p, t in zip((.1, .5, .9), q):
            assert np.any(ratios == t)
            assert w[ok][ratios < t].sum() <= p*w[ok].sum() + 1.e-14
            assert w[ok][ratios <= t].sum() >= p*w[ok].sum() - 1.e-14


def check(epoch, rows):
    ref = json.loads((HERE.parent / REFS[epoch]).read_text())
    with np.load(HERE / "measured" / epoch / "medians.npz") as data:
        m = data["m_s2"]
        for k, label in enumerate(("l", "q")):
            for j, grid in enumerate(("256", "512")):
                rings = ref["meshes"][grid]["frames"][label]
                for i, r in enumerate((8, 12, 16)):
                    ring, = [x for x in rings if x["radius_proper_kpc"] == r]
                    original = [ring["inward_median_m_s2"][f] for f in data["fields"]]
                    np.testing.assert_allclose(m[j, k, :, i, k, 1], original, rtol=1.e-9, atol=1.e-25)
        assert (m[:, 0, :3, :, 2:] > 0).all() and (m[:, 0, 3:, :, 2:] < 0).all()
        for row in rows:
            if row["stage"] == epoch:
                check_ratio(row, data)
    print(epoch, "60 spin-plane medians checked", "and 36 ratio quantiles" if rows else "")


if __name__ == "__main__":
    assert __debug__ and len(sys.argv) in (1, 2)
    rows = []
    if len(sys.argv) == 2:
        rows = json.loads(Path(sys.argv[1]).read_text())
        assert len(rows) == 12 and {(r["stage"], r["radius_kpc"], r["normals"]) for r in rows} == {
            (e, r, n) for e in REFS for r in (8, 12, 16) for n in (144, 576)}
    for stage in REFS:
        check(stage, rows)
