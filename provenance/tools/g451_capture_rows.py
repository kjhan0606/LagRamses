"""Distinguish storage order from changes to stars or the remnant cloud in 1921491."""
from pathlib import Path
import json
import sys
import math
import h5py
import numpy as np
from scipy.spatial import cKDTree


def align(left, right, family):
    """Stars carry unique IDs. Cloud members share a signed ID within the group."""
    def select(data):
        rows = np.flatnonzero(data["ptypep"] == family)
        return rows[np.argsort(data["identity"][rows])]
    i, j = select(left), select(right)
    ids = left["identity"][i]
    np.testing.assert_array_equal(ids, right["identity"][j])
    if len(i) == 0:
        raise ValueError("Empty particle family")
    extra = {}
    if family == 1:
        if len(np.unique(ids)) != len(i) or not (ids > 0).all():
            raise ValueError("Invalid stellar IDs")
    elif family == 2:
        if len(np.unique(ids)) != 1 or ids[0] >= 0:
            raise ValueError("Expected one remnant cloud")
        def points(data, rows):
            return np.column_stack([data[f"x_{k}"][rows] for k in (1, 2, 3)]) % 1.
        a, b = points(left, i), points(right, j)
        distances, idx = cKDTree(b, boxsize=1.).query(a, k=2)
        rev_dist, reverse = cKDTree(a, boxsize=1.).query(b, k=2)
        if (not np.array_equal(reverse[idx[:, 0], 0], np.arange(len(i)))
                or not (distances[:, 0] < distances[:, 1]).all()
                or not (rev_dist[:, 0] < rev_dist[:, 1]).all()):
            raise ValueError("Cloud match lacks a unique mutual nearest neighbour")
        j = j[idx[:, 0]]
        extra = dict(cloud_id=int(ids[0]), max_distance=float(distances[:, 0].max()),
                     min_second_distance=float(distances[:, 1].min()))
    else:
        raise ValueError("Unrecognized particle family")
    fields = {}
    for key in sorted(left):
        x, y = left[key][i], right[key][j]
        if not (np.isfinite(x).all() and np.isfinite(y).all()):
            raise ValueError("Nonfinite field "+key)
        diff = x != y
        row = dict(unequal=int(diff.sum()))
        if x.dtype.kind == 'f':
            dx = x-y
            if key in ("x_1", "x_2", "x_3"):
                dx -= np.rint(dx)
            delta = float(abs(dx).max())
            scale = max(float(abs(x).max()), float(abs(y).max()), np.finfo(float).tiny)
            row.update(absolute=delta, scaled=delta/scale)
        fields[key] = row
    return dict(count=len(i), moved=int((i != j).sum()), fields=fields, **extra)


def read(f):
    from g451_repack import P_FIELDS, stored_values
    p = f["particles"]
    if (f["header"].attrs["boxlen"].item() != 1. or f["header"].attrs["nstep_coarse"].item() != 4
            or f["sinks/idsink"][:].tolist() != [2] or p.attrs["nstar_tot"].item() != 4
            or set(p) != P_FIELDS | {"npart_per_cpu", "stellar_source_model_values"}):
        raise ValueError("Unexpected catalogue")
    data = {key: stored_values(p[key]) for key in P_FIELDS}
    if any(v.shape != (2113,) for v in data.values()):
        raise ValueError("Unexpected particle count")
    star, cloud = (data["ptypep"] == k for k in (1, 2))
    if star.sum() != 4 or cloud.sum() != 2109:
        raise ValueError("Unexpected population")
    np.testing.assert_allclose(math.fsum(data["mass"][cloud]), f["sinks/msink"][0], rtol=1.e-11, atol=0.)
    return data


if __name__ == "__main__":
    root = Path(sys.argv[1])
    pair = []
    for name in ("continuous", "resume"):
        with h5py.File(root/name/"output_00002/data_00002.h5") as f:
            pair.append(read(f))
    print(json.dumps(dict(stars=align(*pair, 1), cloud=align(*pair, 2)), indent=2, allow_nan=False))
