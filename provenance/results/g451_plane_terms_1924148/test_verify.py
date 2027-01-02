"""Exercise all comparison axes with synthetic signs and the archived angular weights."""
import csv
from io import StringIO
from pathlib import Path
import json
import sys
import tempfile
import numpy as np
from verify import LABELS, NATIVE, check, verify

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"tools"))
from g451_plane_terms import fractions


def fixture():
    rng = np.random.default_rng(451)
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        folder = root/"z39"
        folder.mkdir()
        with np.load(NATIVE/"z39/samples.npz", allow_pickle=False) as data:
            weights = data["weights"]
        values = rng.integers(-1, 2, size=(2, 2, 5, 3, 722, 3)).astype(float)
        values[:, 0, :3] = 1.
        values[:, 0, 3:] = -1.
        values[:, 1, :, 0] = -1.
        values[0, 0, 2, 0, 2, 2] = 0.
        np.savez(folder/"medians.npz", m_s2=values, weights=weights,
                 fields=LABELS, radii=[8,12,16], meshes=[256,512])
        rows = []
        for k, c in enumerate(("l", "q")):
            for i, radius in enumerate((8, 12, 16)):
                for n, cut in ((144, slice(2, 146)), (576, slice(146, 722))):
                    comps = fractions(values[:, k, :, i, cut], weights[cut])
                    rows.append(dict(centre=c, radius_kpc=radius, planes=n, comparisons=comps))
        (folder/"fractions.json").write_text(json.dumps(dict(stage="z39", rows=rows)))
        table = StringIO()
        verify(root, "z39", csv.writer(table))
        records = list(csv.reader(StringIO(table.getvalue())))
        assert len(records) == 12
        np.testing.assert_allclose(float(records[0][-1]), 1.-weights[2], rtol=1.e-8)
        assert all(float(r[-1]) == 1. for r in records[1:6])
        assert float(records[6][-3]) == 0.
        bad = rows[0]["comparisons"]
        bad["models"]["fine_opposite"] = 0.
        try:
            check(values[:, 0, :, 0, 2:146], weights[2:146], bad)
        except AssertionError:
            return
        raise AssertionError("wrong fraction passed")


if __name__ == "__main__":
    fixture()
    print("Verified synthetic sign changes, zero, interleaving, mesh and native comparisons.")
