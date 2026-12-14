"""DDO 52 mid-plane field and local vector response at fixed physical radii."""
import csv
from itertools import product

import numpy as np

from ddo154_hi_force import write_csv
from ddo52_fixed_field import (A0_CGS, AZIMUTH_SELECTIONS, PRIMARY, REDUCTIONS, RESULTS,
                              UNITS_TIME_S, density_reference, disc_plane_force_components,
                              discrete_reference, sha256)
from ddo52_local_response import MESHES
from ddo52_vector_response import responses

COUNTS = (64, 256, 1024)
BASE = RESULTS / "ddo52_vector_1746290" / "curvature.csv"
GAP = "field_minus_vector_dex"


def sample(path, masses, source, mesh, radii):
    density = density_reference(path, source, mesh, masses)
    factor = source["unit_length_cm"] / (100 * UNITS_TIME_S**2)
    newton, qumond = discrete_reference(density, 1 / mesh, A0_CGS * UNITS_TIME_S**2 / source["unit_length_cm"])
    inward, tangent = disc_plane_force_components(newton, radii, source, nphi=COUNTS[-1])
    field, _ = disc_plane_force_components(qumond, radii, source, nphi=COUNTS[-1])
    return tuple(a * factor for a in (inward, tangent, field))


def sweep(arrays):
    for a in arrays:
        if a.shape != (len(PRIMARY), COUNTS[-1]) or not np.isfinite(a).all():
            raise ValueError("Incomplete azimuthal force grid")
    for count in COUNTS:
        stride = COUNTS[-1] // count
        for row in responses(*(a[:, ::stride] for a in arrays)):
            yield dict(nphi=count, **row)


def summarize(rows, baseline):
    grid = {(r["weighting"], r["selection"], r["mesh"], r["nphi"]): r for r in rows}
    if len(grid) != len(rows) or set(grid) != set(product(REDUCTIONS, AZIMUTH_SELECTIONS, MESHES, COUNTS)):
        raise ValueError("Incomplete or duplicated vector grid")
    refs = {(r["weighting"], r["selection"]): r for r in baseline}
    if len(refs) != len(baseline) or set(refs) != set(product(REDUCTIONS, AZIMUTH_SELECTIONS)):
        raise ValueError("Invalid compiled baseline")
    result = []
    for (weighting, selection), ref in refs.items():
        def get(mesh, count):
            return grid[weighting, selection, mesh, count]
        for k in ("scalar_dex", "vector_dex", "field_dex", "vector_minus_scalar_dex", GAP):
            np.testing.assert_allclose(get(256, 64)[k], float(ref[k]), rtol=0, atol=1e-11, equal_nan=False)
        for axis, fixed, values in (
            ("mesh", COUNTS, lambda c: [get(m, c)[GAP] for m in MESHES]),
            ("nphi", MESHES, lambda m: [get(m, c)[GAP] for c in COUNTS]),
        ):
            for level in fixed:
                a, b, c = values(level)
                if not np.isfinite([a, b, c]).all():
                    raise ValueError("Nonfinite field difference")
                result.append(dict(weighting=weighting, selection=selection, varied=axis,
                                   fixed_count=level, low_dex=a, middle_dex=b, high_dex=c,
                                   first_change_dex=b-a, last_change_dex=c-b,
                                   same_sign=min(a, b, c) > 0 or max(a, b, c) < 0))
    return result


def run(output, inputs, mass_map):
    if sha256(BASE) != "279d2f57800402017052548078f0099c4b1aa35f6bb0cde15c158ea9008bb0f4":
        raise ValueError("Expected Grammar 1746290")
    metadata, source, _, angles, radii, primary = inputs
    np.testing.assert_array_equal(angles[primary], PRIMARY)
    rows = []
    for weighting in REDUCTIONS:
        path, stars, gas = mass_map(metadata, weighting)
        for mesh in MESHES:
            arrays = sample(path, [stars, gas], source, mesh, radii[primary])
            rows.extend(dict(weighting=weighting, mesh=mesh, **row) for row in sweep(arrays))
    with BASE.open() as stream:
        drift = summarize(rows, list(csv.DictReader(stream)))
    write_csv(output / "vector_grid.csv", rows)
    write_csv(output / "vector_drift.csv", drift)
