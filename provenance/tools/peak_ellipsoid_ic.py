"""Change only the fine ellipsoid of the validated spherical pilot."""
import json
from pathlib import Path
import sys
import numpy as np
from peak_reference_zoom import config
from peak_tier_ic import prepare, check

if sys.argv[1] == "prepare":
    choice = json.loads(Path("design.json").read_text())
    trial, = [d for d in choice["designs"] if d["margin_L14"] == 12]
    assert choice["n_cells"] == 50
    matrix = np.array(trial["matrix_in_box_units"])
    assert np.isfinite(matrix).all() and np.linalg.eigvalsh(matrix).min() > 0
    np.testing.assert_allclose(matrix, matrix.T, atol=1.e-10)
    prepare("pilot")
    for b in ("l","q"):
        path = Path(b,"work/music.conf")
        assert path.read_bytes() == Path("original",b,"work/music.conf").read_bytes()
        cfg = config(str(path))
        setup = cfg["setup"]
        centre = np.fromstring(setup["region_ellipsoid_center"],sep=",")
        np.testing.assert_array_equal(256*centre-.5,choice["centre"])
        for axis, row in enumerate(matrix):
            setup[f"region_ellipsoid_matrix[{axis}]"] = ", ".join(map(str,row))
        with path.open("w") as out:
            cfg.write(out)
elif sys.argv[1] == "check":
    check("pilot")
else:
    raise ValueError(sys.argv[1])
