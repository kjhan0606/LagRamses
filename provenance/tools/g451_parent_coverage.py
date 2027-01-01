"""Map G451 collisionless halo members to the z=99 zoom refinement masks."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g434_trace_density import grid


def mask_counts(mask, offset, cells, width):
    """Count marked children of each level-8 cell, including clipped footprints."""
    counts = np.zeros(len(cells), dtype=np.int64)
    for i, start in enumerate(cells*width-offset):
        lo, hi = np.maximum(start, 0), np.minimum(start+width, mask.shape[::-1])
        if np.all(lo < hi):
            block = mask[tuple(slice(a,b) for a,b in zip(lo[::-1],hi[::-1]))]
            if not np.all(np.isin(block, [-1., 0., 1.])):
                raise ValueError("Unexpected mask value")
            counts[i] = np.count_nonzero(block == 1)
    return counts


def zoom_cells(ids, mapping, shift):
    if (not np.issubdtype(ids.dtype, np.integer) or np.any((ids < 1) | (ids > len(mapping)))
            or len(np.unique(ids)) != len(ids)):
        raise ValueError("Invalid parent IDs")
    xyz = mapping[ids.astype(np.int64)-1].astype(np.int64)
    if np.any((xyz < 0) | (xyz >= 256)) or len(np.unique(xyz, axis=0)) != len(ids):
        raise ValueError("Invalid Lagrangian cell assignment")
    return (xyz + shift) % 256


def radial_sample(path, centre, limit, z):
    ids, radii = [], []
    with h5py.File(path) as f:
        a, size, h0 = (np.asarray(f["header"].attrs[k]).item() for k in ("aexp", "boxlen_ini", "h0"))
        np.testing.assert_allclose([a, size, h0], [1/(1+z), 25., 67.36], rtol=1e-7)
        particles = f["particles"]
        if len(particles["identity"]) != 256**3:
            raise ValueError("Unexpected collisionless parent")
        for start in range(0, 256**3, 262144):
            section = slice(start, start+262144)
            pos = np.column_stack([particles[f"x_{j}"][section] for j in (1,2,3)]).astype(float)
            if not np.all((pos >= 0) & (pos < 1)):
                raise ValueError("Invalid parent position")
            delta = pos-centre
            radius = np.linalg.norm(delta-np.rint(delta), axis=1)*(size*1e5*a/h0)
            keep = radius <= limit
            ids.append(particles["identity"][section][keep])
            radii.append(radius[keep])
    return np.concatenate(ids), np.concatenate(radii)


def coverage(ids, radii, trace, counts, width, r200, apertures):
    traced = np.isin(ids, trace)
    full = counts == width**3
    if np.any(traced & ~full):
        raise ValueError("A traced cell is missing marked children")

    def first(which):
        if not which.any():
            return None
        j = int(np.argmin(np.where(which, radii, np.inf)))
        return dict(id=int(ids[j]), proper_kpc=float(radii[j]), marked_children=int(counts[j]))

    def aperture(r):
        inside = radii <= r
        n = int(inside.sum())
        marked = int(counts[inside].sum())
        return dict(proper_kpc=r, parent_particles=n, outside_trace=int((inside & ~traced).sum()),
                    incomplete=int((inside & ~full).sum()), empty=int((inside & (counts == 0)).sum()),
                    marked_volume_fraction=marked/(n*width**3) if n else None)
    return dict(first_outside_trace=first(~traced), first_incomplete=first(~full), first_empty=first(counts==0),
                at_r200c=aperture(r200), rings=[aperture(r) for r in apertures],
                outside_trace_inside_r200c=[
                    dict(id=int(ids[i]), proper_kpc=float(radii[i]), marked_children=int(counts[i]))
                    for i in np.argsort(radii) if radii[i] <= r200 and not traced[i]])


def measure(parent, seed, mapping, apertures):
    shift = np.asarray(json.loads((seed/"regions.json").read_text())["g451"]["shift"])
    assert shift.shape == (3,) and np.issubdtype(shift.dtype, np.integer)
    with np.load("cohorts.npz", allow_pickle=False) as cohorts:
        trace = cohorts["trace"]
    points = np.loadtxt(seed/"points.txt")
    assert len(trace) == len(points) == 2015
    expected = zoom_cells(trace, mapping, np.zeros(3, dtype=int))
    np.testing.assert_array_equal(sorted(map(tuple, expected)), sorted(map(tuple, points*256-.5)))
    samples, report = {}, {}
    for i, z in enumerate((4,1,0), 1):
        halo, = json.loads(Path(f"z{z}.json").read_text())["profiles"]
        r200 = 1000*halo["r200c_mpc"]
        assert halo["crossing_bracketed"] and max(apertures) < r200
        ids, radii = radial_sample(parent/f"output_{i:05d}/data_{i:05d}.h5", halo["centre_box"], 2*r200, z)
        inside = ids[radii <= r200]
        assert len(inside) == halo["enclosed_particles"]
        assert np.isin(inside, trace).sum() == halo["cohort_counts_in_r200c"]["trace"]
        samples[z] = ids, radii, r200, zoom_cells(ids, mapping, shift)
        report[z] = dict(group=halo["group_id"], search_proper_kpc=2*r200, masks={})

    def check(branch):
        level, model = branch
        mask, off = grid(seed/model/"ics"/f"level_{level:03d}"/"ic_refmap", 99, level,
                         omega_m=.315 if model=="l" else .0493017)
        width = 2**(level-8)
        assert np.all(mask_counts(mask, off, zoom_cells(trace,mapping,shift), width) == width**3)
        return {z:coverage(ids, radii, trace, mask_counts(mask,off,cells,width), width, r200, apertures)
                for z,(ids,radii,r200,cells) in samples.items()}

    branches = [(level, model) for level in (12,13) for model in "lq"]
    with ThreadPoolExecutor(max_workers=2) as pool:
        for (level,model), data in zip(branches,pool.map(check,branches),strict=True):
            for z,row in data.items():
                report[z]["masks"][f"{model}{level}"] = row
    return dict(epochs=report, shift_xyz=shift.tolist(),
                scope="Collisionless parent positions and inferred initial cells. Each mask is the "
                      "GRAFIC input at that level. Null first radii mean none inside twice R200c. "
                      "The masks do not predict actual zoom membership or QUMOND orbits.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks are required")
    parent, seed, mapping = map(Path, sys.argv[1:])
    result = measure(parent, seed, np.load(mapping, mmap_mode="r"), (.25,.5,1.,2.,4.,8.,12.,16.,20.87))
    print(json.dumps(result, indent=2, allow_nan=False))
