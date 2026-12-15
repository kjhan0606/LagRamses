"""NGC 5068 at fixed locations with a free uniform acceleration of the frame."""
from pathlib import Path
import sys

import numpy as np

from mhongoose_frames import check
from mhongoose_nfield import CASES, CONFIGS, INDEX, MESHES, RADII, RAYS, write_csv
from mhongoose_n5068 import read


def inputs(directory, plane, origin, mesh):
    rows = read(directory / "parameters.csv")
    names = [(r["plane"], r["origin"], r["map"]) for r in rows if int(r["mesh"]) == mesh]
    if names != [(plane, origin, cfg) for cfg in CONFIGS]:
        raise ValueError("Field index and metadata disagree")
    with np.load(directory / "fields.npz") as z:
        def stack(key):
            return np.stack([z[f"{mesh}_{cfg}_{key}"] for cfg in CONFIGS])
        gas, stars = stack("gas"), stack("stars")
        paired, clean = stack("paired"), stack("clean")
        if (paired.shape != (2, 13, 11) or not paired.all() or clean.shape != paired.shape
                or gas.shape != (2, 2, 13, 2, 11) or stars.shape != gas.shape):
            raise ValueError("Incomplete paired sample")
        np.testing.assert_allclose(gas+stars, stack("g")[:, :, :, RAYS], atol=1e-23, rtol=1e-9)
    for fields in (gas, stars):
        delta = fields[:, 1] - fields[:, 0]
        np.testing.assert_allclose(delta[:, :, 0], -delta[:, :, 1], atol=1e-23, rtol=1e-9)
        np.testing.assert_allclose(delta, np.broadcast_to(delta[:, :1], delta.shape),
                                   atol=1e-23, rtol=1e-9)
    return gas, stars, clean


def evaluate(gas, stars, idx):
    # Release the frame for each map and angle first. A surviving triplet must
    # then admit a Cartesian vector. The combined test uses one vector for both maps.
    g, s = gas[:, 0, idx], stars[:, 0, idx]
    result = check(g, s, 0., 1.)
    # The relaxed bound must be independent of the initial uniform acceleration,
    # even when a different vector is subtracted from each of the two components.
    alt = check(gas[:, 1, idx], stars[:, 1, idx], 0., 1.)
    for key in ("arbitrary_003", "arbitrary_005", "uniform_003", "uniform_005"):
        if result[key] != alt[key]:
            raise ArithmeticError("Independent frame decision changed with the initial frame")
    a, b = result["lower_bound_dex"], alt["lower_bound_dex"]
    if (a is None) != (b is None) or (a is not None and abs(a-b) > 1e-7):
        raise ArithmeticError("Angular bound changed with the initial frame")
    return result


def run(root, out):
    records, summary = [], []
    for task, (plane, origin) in enumerate(CASES):
        for mesh in MESHES:
            gas, stars, clean = inputs(root / str(task) / "products", plane, origin, mesh)
            key = dict(plane=plane, origin=origin, mesh=mesh)
            rows = []
            for indices in INDEX:
                result = evaluate(gas, stars, indices)
                rows.append(dict(**key, middle_arcsec=int(RADII[indices[1]]),
                                 clear=clean[:, indices].all(), **result))
            records.extend(rows)
            least, radius = min(((r["lower_bound_dex"], r["middle_arcsec"]) for r in rows
                                 if r["lower_bound_dex"] is not None), default=(None, None))
            counts = {}
            for tol in ("003", "005"):
                counts["angular_"+tol] = sum(r["arbitrary_"+tol] for r in rows)
                for test in ("uniform_", "common_"):
                    counts[test+tol] = sum(r[test+tol] == "feasible" for r in rows)
                    counts[test+"boundary_"+tol] = sum(r[test+tol] == "boundary" for r in rows)
            summary.append(dict(**key, covered=len(rows), clear=sum(r["clear"] for r in rows),
                                best_bound_dex=least, best_middle_arcsec=radius, **counts))
    if len(records) != 108 or len(summary) != 12:
        raise ValueError("Incomplete set of maps")
    out.mkdir()
    write_csv(out / "triplets.csv", records)
    write_csv(out / "summary.csv", summary)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
