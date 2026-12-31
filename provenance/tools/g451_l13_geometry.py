"""Check a common level-13 grid for the real G451 initial trace."""
import json
import math
from pathlib import Path
import sys

import numpy as np

from dwarf_enclosure import covered
from zoom_target_grids import config, grids


def transfer_range(path):
    table = np.loadtxt(path)
    k = table[:, 0]
    assert table.shape[1] == 13 and np.isfinite(table).all()
    assert k[0] > 0 and (np.diff(k) > 0).all()
    return [float(k[0]), float(k[-1])]


def prepare(left, right, normalization):
    points = np.loadtxt("points.txt")
    cells = np.floor(256 * points).astype(int)
    assert len(points) == len(np.unique(cells, axis=0)) == 2015
    assert np.all((cells >= 0) & (cells < 256))
    np.testing.assert_allclose(256 * points, cells + 0.5, rtol=0, atol=1.e-9)

    norm = json.loads(Path(normalization).read_text())
    corner = math.sqrt(3) * math.pi * 2**13 / 25
    sources = {}
    for model, table in (("l", left), ("q", right)):
        folder = Path(model)
        deck = config(folder / "base.conf")
        setup, cosmology = deck["setup"], deck["cosmology"]
        assert setup.getint("levelmin") == 8 and setup.getint("levelmax") == 12
        assert setup.getint("zstart") == norm["redshift"] == 99
        assert setup.getfloat("boxlength") == 25
        assert setup.getboolean("require_transfer_k_coverage") and setup.getboolean("kspace_TF")
        assert cosmology.getfloat("H0") == 100 * norm["h"]
        assert cosmology.getfloat("Omega_b") == norm["omega_b"]
        assert setup.getboolean("baryons") == (model == "l")
        assert deck["output"].getboolean("grafic_gas_only", fallback=False) == (model == "q")
        assert [deck["random"].getint(f"seed[{level}]") for level in range(8, 13)] == list(range(20261103, 20261108))
        assert not deck["random"].get("seed[13]")
        if model == "q":
            assert cosmology.getfloat("Omega_m") == norm["omega_m"] == norm["omega_b"]
            assert setup.getfloat("force_pnorm") == norm["force_pnorm"]
            assert setup.getfloat("vfact_scale") == norm["velocity_factor_scale"]
        else:
            assert cosmology.getfloat("Omega_m") == 0.315

        centre = np.fromstring(setup["region_ellipsoid_center"], sep=",", dtype=np.float32).astype(float)
        matrix = np.array([
            np.fromstring(setup[f"region_ellipsoid_matrix[{i}]"], sep=",", dtype=np.float32)
            for i in range(3)
        ], dtype=float)
        # Eight L13 cells give the same comoving padding as four L12 cells.
        assert covered(cells, 8, centre, matrix, level=13).all()
        previous = Path(cosmology["transfer_file"])
        previous_range = transfer_range(previous)
        extended = transfer_range(table)
        assert previous_range[1] < corner < extended[1]
        assert extended[0] <= 2 * math.pi / 25
        sources[model] = dict(original_table=str(previous), original_range_h_mpc=previous_range,
                              extended_table=table, extended_range_h_mpc=extended)

        setup["levelmax"] = "13"
        deck["random"]["seed[13]"] = "20261108"
        cosmology["transfer_file"] = table
        with (folder / "music.conf").open("x") as stream:
            deck.write(stream)
    return dict(traced_parent_cells=len(cells), padding_l13=8, shared_l13_seed=20261108,
                required_fourier_corner_h_mpc=corner, transfer_tables=sources)


def verify():
    reference = json.loads(Path("reference.json").read_text())["g451"]
    checked = {}
    for model in ("l", "q"):
        folder = Path(model)
        log = folder / "music.conf_log.txt"
        text = log.read_text()
        assert "Input transfer table covers the nonzero Fourier modes at levels 8--13" in text
        assert "RAR_GEOMETRY_COMPLETE" in text
        assert "GENERATING WHITE NOISE" not in (folder / "stdout.txt").read_text()
        assert not (folder / "ics").exists() and not any(folder.glob("wnoise_*"))
        checked[model] = grids(log, last=13)
    assert checked["l"] == checked["q"]
    geometry = checked["l"]
    assert list(geometry["shift"]) == reference["shift"]
    rows = {}
    for kind in ("poisson", "convolution"):
        rows[kind] = []
        for (level, origin, size), old in zip(geometry[kind][:-1], reference[kind], strict=True):
            assert level == old[0]
            rows[kind].append(dict(level=level, origin_changed=list(origin) != old[1],
                                   size_changed=list(size) != old[2]))
    # The convolution on a refined patch doubles each logged dimension.
    fine_fft = [2 * n for n in geometry["convolution"][-1][2]]
    return dict(geometry=geometry, existing_level_changes=rows, l13_fft_shape=fine_fft,
                l13_double_array_bytes=8 * math.prod(fine_fft),
                l13_rectangle_cells=math.prod(geometry["poisson"][-1][2]))


if __name__ == "__main__":
    assert __debug__
    mode = sys.argv[1]
    assert mode in ("prepare", "verify")
    result = prepare(*sys.argv[2:]) if mode == "prepare" else verify()
    print(json.dumps(result, indent=2, allow_nan=False))
