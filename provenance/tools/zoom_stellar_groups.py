"""Find spatial stellar associations without halo centres in native zoom outputs."""
import argparse
from itertools import product
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.spatial import cKDTree
from scipy.cluster.hierarchy import DisjointSet

from ramses_snapshot_units import physical_units


def groups(xyz, mass, ids, box_kpc, link_kpc, min_stars):
    if not (np.isfinite(box_kpc) and 0 < link_kpc < box_kpc / 4 and min_stars >= 1):
        raise ValueError("Require a positive physical linking length smaller than a quarter box and a positive count")
    link = link_kpc / box_kpc
    if (xyz.shape != (len(mass), 3) or ids.shape != mass.shape
            or not np.isfinite(xyz).all() or np.any((xyz < 0) | (xyz > 1))
            or not np.isfinite(mass).all() or np.any(mass <= 0)
            or len(np.unique(ids)) != len(ids) or np.any(ids <= 0)):
        raise ValueError("Invalid stellar catalogue")
    xyz = xyz % 1.
    # All stars in one voxel are within the linking length. Only pairs of
    # occupied voxels need a distance test, even for a dense stellar core.
    side = int(np.ceil(np.sqrt(3.) / link))
    voxels = {}
    for i, key in enumerate(np.floor(xyz * side).astype(np.int64)):
        voxels.setdefault(tuple(key), []).append(i)
    trees = {}
    sets = DisjointSet(voxels)
    reach = int(np.ceil(link * side))
    offsets = [step for step in product(range(-reach, reach + 1), repeat=3)
               if step > (0, 0, 0) and np.linalg.norm(np.maximum(np.abs(step)-1, 0)) <= link * side]
    for cell, members in voxels.items():
        for step in offsets:
            other = tuple((i + j) % side for i, j in zip(cell, step))
            if other not in voxels or sets.connected(cell, other):
                continue
            small, big = (cell, other) if len(members) <= len(voxels[other]) else (other, cell)
            if big not in trees:
                trees[big] = cKDTree(xyz[voxels[big]], boxsize=1.)
            distance, _ = trees[big].query(xyz[voxels[small]], k=1)
            if distance.min() <= link:
                sets.merge(cell, other)
    objects = []
    for component in sets.subsets():
        idx = np.concatenate([voxels[key] for key in sorted(component)])
        if len(idx) < min_stars:
            continue
        idx = idx[np.argsort(ids[idx])]
        pos, weights = xyz[idx], mass[idx]
        total = float(weights.sum())
        delta = (pos - pos[0] + .5) % 1. - .5
        row = dict(first_star_id=int(ids[idx[0]]), stars=len(idx), stellar_mass_msun=total,
                   centre_box=None, half_mass_radius_kpc=None)
        # A percolating group can have an ambiguous periodic centroid.
        if np.all(np.ptp(delta, axis=0) < .5):
            offset = np.average(delta, weights=weights, axis=0)
            radii = np.linalg.norm(delta - offset, axis=1) * box_kpc
            order = np.argsort(radii)
            at_half = np.searchsorted(np.cumsum(weights[order]), total / 2.)
            row.update(centre_box=((pos[0]+offset) % 1.).tolist(),
                       half_mass_radius_kpc=float(radii[order[at_half]]))
        objects.append(row)
    return sorted(objects, key=lambda row: (-row["stellar_mass_msun"], row["first_star_id"]))


def measure(path, link_kpc, min_stars):
    with h5py.File(path) as handle:
        h = handle["header"].attrs
        a, box, h0, om = (np.asarray(h[k]).item() for k in ("aexp", "boxlen_ini", "h0", "omega_m"))
        units = physical_units(path, a, box, h0, om)
        p = handle["particles"]
        n = int(np.asarray(p.attrs["npart_total"]).item())
        if any(p[k].shape != (n,) for k in ("mass", "identity", "ptypep", "x_1", "x_2", "x_3")):
            raise ValueError("Particle fields have inconsistent lengths")
        positions, masses, identities = [], [], []
        zero_mass = 0
        for start in range(0, n, 262144):
            sl = slice(start, start + 262144)
            stars = np.flatnonzero(p["ptypep"][sl] == 1)
            if not len(stars):
                continue
            weight = p["mass"][sl][stars].astype(float)
            if not np.isfinite(weight).all() or np.any(weight < 0):
                raise ValueError("Invalid current stellar mass")
            zero_mass += int(np.count_nonzero(weight == 0))
            live = stars[weight > 0]
            masses.append(weight[weight > 0] * units.mass_msun)
            identities.append(p["identity"][sl][live])
            positions.append(np.column_stack([p[f"x_{k}"][sl][live] for k in (1, 2, 3)]))
    pos = np.concatenate(positions) if positions else np.empty((0, 3))
    mass = np.concatenate(masses) if masses else np.empty(0)
    ids = np.concatenate(identities) if identities else np.empty(0, dtype=int)
    found = groups(pos, mass, ids,
                   units.box_kpc, link_kpc, min_stars)
    return dict(scale_factor=a, physical_box_kpc=units.box_kpc, link_proper_kpc=link_kpc,
                min_stars=min_stars, particle_records=n, positive_mass_stars=len(mass),
                zero_mass_stars=zero_mass, groups=found)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--link-kpc", type=float, required=True)
    parser.add_argument("--min-stars", type=int, required=True)
    args = parser.parse_args()
    print(json.dumps(measure(args.snapshot, args.link_kpc, args.min_stars), indent=2, allow_nan=False))
