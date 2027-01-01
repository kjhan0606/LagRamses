"""Find spatial stellar associations without halo centres in native zoom outputs."""
import argparse
from itertools import product
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.spatial import cKDTree
from scipy.cluster.hierarchy import DisjointSet

from ramses_snapshot_units import M_PER_KPC, physical_units


def spin_after_omitting_each_star(weights, angular_momenta, mean_j, axis, angular_scale, eps):
    """Measure the sensitivity of the oriented spin to omitting any one star."""
    # A single surviving star is exactly at rest about its own centroid.
    # Subtracting two large terms can otherwise invent an axis at high mass ratio.
    if len(weights) <= 2:
        return dict(defined_axes=0, undefined_axes=len(weights), maximum_axis_change_deg=None)
    remaining = 1. - weights
    contribution = weights[:, None] * angular_momenta
    # Recentring both position and velocity after dropping particle i gives
    # j_without_i = ((1-w_i) * mean_j - w_i * j_i) / (1-w_i)**2.
    # The denominator is positive and does not affect the direction.
    numerators = remaining[:, None] * mean_j - contribution
    tolerance = eps * (remaining * angular_scale + np.linalg.norm(contribution, axis=1))
    valid = (remaining > eps) & (np.linalg.norm(numerators, axis=1) > tolerance)
    directions = numerators[valid]
    angles = np.degrees(np.arctan2(np.linalg.norm(np.cross(directions, axis), axis=1), directions @ axis))
    return dict(defined_axes=int(valid.sum()), undefined_axes=int((~valid).sum()),
                maximum_axis_change_deg=float(angles.max()) if angles.size else None)


def stellar_kinematics(r_kpc, velocity_kms, mass):
    """Use all member stars, in the mass-centroid and bulk-velocity frame."""
    # Subtract a reference velocity before summing to preserve small dispersions.
    v = velocity_kms - velocity_kms[0]
    mean_offset = np.average(v, axis=0, weights=mass)
    v -= mean_offset
    v2 = np.einsum("ij,ij->i", v, v)
    weights = mass / mass.sum()
    mean_v2 = weights @ v2
    angular_momenta = np.cross(r_kpc, v)
    j = weights @ angular_momenta
    spin = np.linalg.norm(j)
    radius = np.linalg.norm(r_kpc, axis=1)
    angular_scale = weights @ (radius * np.sqrt(v2))
    eps = 64 * np.finfo(float).eps
    row = dict(bulk_velocity_kms=(velocity_kms[0] + mean_offset).tolist(),
               specific_j_kpc_kms=float(spin), rms_speed_kms=float(np.sqrt(mean_v2)),
               spin_axis=None, kappa_co=None, effective_stellar_count=float(1. / (weights @ weights)),
               leave_one_out_spin=None)
    if spin <= eps * angular_scale or mean_v2 == 0:
        return row
    axis = j / spin
    # axis x r points along positive azimuth, with magnitude R_cyl.
    tangent = np.cross(axis, r_kpc)
    cyl = np.linalg.norm(tangent, axis=1)
    resolved = cyl > eps * radius
    v_phi = np.divide(np.einsum("ij,ij->i", v, tangent), cyl,
                      out=np.zeros_like(cyl), where=resolved)
    fraction = (weights @ np.maximum(v_phi, 0.)**2) / mean_v2
    if not 0 <= fraction <= 1. + eps:
        raise ValueError("Invalid co-rotating kinetic energy fraction")
    row.update(spin_axis=axis.tolist(), kappa_co=float(min(1., fraction)),
               leave_one_out_spin=spin_after_omitting_each_star(
                   weights, angular_momenta, j, axis, angular_scale, eps))
    return row


def groups(xyz, mass, ids, box_kpc, link_kpc, min_stars, velocity_kms=None, *, visit=None):
    if not (np.isfinite(box_kpc) and 0 < link_kpc < box_kpc / 4 and min_stars >= 1):
        raise ValueError("Require a positive physical linking length smaller than a quarter box and a positive count")
    link = link_kpc / box_kpc
    if (xyz.shape != (len(mass), 3) or ids.shape != mass.shape
            or not np.isfinite(xyz).all() or np.any((xyz < 0) | (xyz > 1))
            or not np.isfinite(mass).all() or np.any(mass <= 0)
            or len(np.unique(ids)) != len(ids) or np.any(ids <= 0)):
        raise ValueError("Invalid stellar catalogue")
    if velocity_kms is not None and (velocity_kms.shape != xyz.shape or not np.isfinite(velocity_kms).all()):
        raise ValueError('Invalid stellar velocities')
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
        if velocity_kms is not None:
            row['kinematics'] = None
        # A percolating group can have an ambiguous periodic centroid.
        if np.all(np.ptp(delta, axis=0) < .5):
            offset = np.average(delta, weights=weights, axis=0)
            radii = np.linalg.norm(delta - offset, axis=1) * box_kpc
            order = np.argsort(radii)
            at_half = np.searchsorted(np.cumsum(weights[order]), total / 2.)
            row.update(centre_box=((pos[0]+offset) % 1.).tolist(),
                       half_mass_radius_kpc=float(radii[order[at_half]]))
            if velocity_kms is not None:
                row['kinematics'] = stellar_kinematics((delta-offset)*box_kpc, velocity_kms[idx], weights)
        if visit is not None:
            visit(row, ids[idx], pos, weights, None if velocity_kms is None else velocity_kms[idx])
        objects.append(row)
    return sorted(objects, key=lambda row: (-row["stellar_mass_msun"], row["first_star_id"]))


def measure(path, link_kpc, min_stars, *, kinematics=False, visit=None):
    with h5py.File(path) as handle:
        h = handle["header"].attrs
        a, box, h0, om = (np.asarray(h[k]).item() for k in ("aexp", "boxlen_ini", "h0", "omega_m"))
        units = physical_units(path, a, box, h0, om)
        p = handle["particles"]
        n = int(np.asarray(p.attrs["npart_total"]).item())
        fields = ["mass", "identity", "ptypep", "x_1", "x_2", "x_3"]
        if kinematics and n:
            fields.extend(["v_1", "v_2", "v_3"])
        if any(p[k].shape != (n,) for k in fields):
            raise ValueError("Particle fields have inconsistent lengths")
        positions, masses, identities = [], [], []
        velocities = []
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
            if kinematics:
                velocities.append(np.column_stack([p[f"v_{k}"][sl][live] for k in (1, 2, 3)]))
            positions.append(np.column_stack([p[f"x_{k}"][sl][live] for k in (1, 2, 3)]))
    pos = np.concatenate(positions) if positions else np.empty((0, 3))
    mass = np.concatenate(masses) if masses else np.empty(0)
    ids = np.concatenate(identities) if identities else np.empty(0, dtype=int)
    vel = None
    if kinematics:
        vel = np.concatenate(velocities) if velocities else np.empty((0, 3))
        vel = vel * (units.box_kpc * M_PER_KPC / units.time_seconds / 1000.)
    found = groups(pos, mass, ids,
                   units.box_kpc, link_kpc, min_stars, vel, visit=visit)
    return dict(scale_factor=a, physical_box_kpc=units.box_kpc, link_proper_kpc=link_kpc,
                min_stars=min_stars, particle_records=n, positive_mass_stars=len(mass),
                zero_mass_stars=zero_mass, groups=found)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--link-kpc", type=float, required=True)
    parser.add_argument("--min-stars", type=int, required=True)
    parser.add_argument("--kinematics", action="store_true",
                        help="Measure stellar angular momentum and co-rotating energy for each group")
    args = parser.parse_args()
    print(json.dumps(measure(args.snapshot, args.link_kpc, args.min_stars, kinematics=args.kinematics), indent=2, allow_nan=False))
