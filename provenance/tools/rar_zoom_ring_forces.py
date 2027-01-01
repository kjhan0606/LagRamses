"""Read actual leaf forces and cell sizes on rings in a cosmological zoom snapshot."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import cell_keys, grid_parent_coordinates
from ngc2403_radial_contrast import STRIDES, contrast_weights
from rar_zoom_gas_rotation import gas_bends, gas_rings, read_gas
from ramses_snapshot_units import M_PER_KPC, physical_units


GRID_CHUNK = 200_000


def locate_grid_rows(amr, level, parent_cell):
    """Resolve only the queried parent-cell keys, without sorting the whole mesh."""
    nside = 2 ** (level - 1)
    keys, inverse = np.unique(cell_keys(parent_cell, nside), return_inverse=True)
    rows = np.full(len(keys), -1, dtype=np.int64)
    axes = [amr[f"xg_{axis}"] for axis in (1, 2, 3)]
    grids = len(axes[0])
    if any(axis.shape != (grids,) for axis in axes) or amr["son_flag"].shape != (8 * grids,):
        raise ValueError(f"Level {level} has inconsistent oct and child arrays")
    for start in range(0, grids, GRID_CHUNK):
        stop = min(start + GRID_CHUNK, grids)
        centres = np.column_stack([axis[start:stop] for axis in axes])
        if not np.isfinite(centres).all():
            raise ValueError(f"Level {level} has nonfinite oct centres")
        grid_cells = grid_parent_coordinates(centres, level)
        grid_keys = cell_keys(grid_cells, nside)
        matches = np.searchsorted(keys, grid_keys).clip(max=len(keys) - 1)
        found = keys[matches] == grid_keys
        known = matches[found]
        if np.any(rows[known] != -1) or len(np.unique(known)) != len(known):
            raise ValueError(f"Level {level} duplicates a queried oct")
        rows[known] = start + np.flatnonzero(found)
    if np.any(rows < 0):
        raise ValueError(f"Level {level} is missing an oct for at least one sampled point")
    return rows[inverse]


def take_cells(dataset, cell_rows):
    """Gather one scalar per cell, preserving repeated rays and input order."""
    indices, inverse = np.unique(cell_rows, return_inverse=True)
    if indices.size <= 512:
        return np.asarray(dataset[indices])[inverse]
    if indices[0] < 0 or indices[-1] >= len(dataset):
        raise IndexError("Cell outside the AMR dataset")

    # Long lists of disjoint HDF5 selections are costly to construct.
    # Group sorted rows by storage range. Bound each slab to 65536
    # elements and avoid reading a whole slab for a few isolated rays.
    values = np.empty(indices.size, dtype=dataset.dtype)
    blocks = indices // 65536
    edges = np.r_[0, np.flatnonzero(np.diff(blocks)) + 1, indices.size]
    for start, stop in zip(edges[:-1], edges[1:]):
        rows = indices[start:stop]
        if rows.size < 64:
            values[start:stop] = dataset[rows]
        else:
            first = int(rows[0])
            slab = dataset[first:int(rows[-1]) + 1]
            values[start:stop] = slab[rows - first]
    return values[inverse]


def leaf_forces(handle, points, levelmin, levelmax):
    """Return the storage level, row and acceleration of each sampled leaf."""
    if not 1 <= levelmin <= levelmax <= 22:
        raise ValueError("AMR levels exceed the supported 64-bit coordinate key range")
    level_at_point = np.zeros(len(points), dtype=int)
    row_at_point = np.empty(len(points), dtype=np.int64)
    force_at_point = np.empty((len(points), 3))
    active = np.arange(len(points))
    for level in range(levelmin, levelmax + 1):
        if not len(active):
            break
        amr = handle[f"amr/level_{level}"]
        cells = np.floor(points[active] * 2**level).astype(np.int64)
        grid_rows = locate_grid_rows(amr, level, cells // 2)
        cell_rows = 8 * grid_rows + (cells % 2) @ np.array([1, 2, 4])
        children = take_cells(amr["son_flag"], cell_rows)
        if not np.isin(children, (0, 1)).all():
            raise ValueError(f"Level {level} has an unexpected son flag")
        is_leaf = children == 0
        finished = active[is_leaf]
        if len(finished):
            gravity = handle[f"gravity/level_{level}"]
            axes = [gravity[f"f_{axis}"] for axis in (1, 2, 3)]
            if any(axis.shape != amr["son_flag"].shape for axis in axes):
                raise ValueError(f"Level {level} has inconsistent gravity and mesh arrays")
            force_at_point[finished] = np.column_stack([take_cells(axis, cell_rows[is_leaf]) for axis in axes])
            level_at_point[finished] = level
            row_at_point[finished] = cell_rows[is_leaf]
        active = active[~is_leaf]
    if len(active) or not np.isfinite(force_at_point).all():
        raise ValueError("Missing leaf or nonfinite force in the sampled region")
    return level_at_point, row_at_point, force_at_point


def tracer_apertures(handle, centres, box_kpc, tracer_density_index, *, half_width_kpc=1.):
    """Integrate gas and tracer density over cubic proper apertures on the native leaves.

    Clip each leaf to the aperture in unwrapped coordinates so even a coarse
    cell or an aperture crossing a periodic face contributes its exact volume.
    """
    centres = np.asarray(centres, dtype=float)
    if (centres.ndim != 2 or centres.shape[1] != 3
            or not np.all(np.isfinite(centres) & (centres >= 0) & (centres < 1))
            or not 0 < half_width_kpc < box_kpc/2 < np.inf):
        raise ValueError("Expected finite centres and proper apertures inside the periodic box")
    if not len(centres):
        return []
    attrs = handle["header"].attrs
    first, last = (int(np.asarray(attrs[key]).item()) for key in ("levelmin", "nlevelmax"))
    if not (1 <= first <= last <= 22 and np.asarray(attrs["boxlen"]).item() == 1
            and np.asarray(attrs["nboundary"]).item() == 0):
        raise ValueError("Expected native AMR in a periodic unit box")

    half = half_width_kpc / box_kpc
    lower, upper = centres - half, centres + half
    starts = np.floor(lower * 2**first).astype(np.int64)
    ends = np.ceil(upper * 2**first).astype(np.int64)
    initial_cells = [start + np.indices(tuple(stop-start), dtype=np.int64).reshape(3, -1).T
                     for start, stop in zip(starts, ends, strict=True)]
    cells = np.concatenate(initial_cells)
    owners = np.repeat(np.arange(len(centres)), [len(part) for part in initial_cells])
    children = (np.arange(8)[:, None] >> np.arange(3)) & 1
    volume, gas_mass, tracer_mass = np.zeros((3, len(centres)))
    leaf_count = np.zeros(len(centres), dtype=np.int64)
    central_fraction = np.full(len(centres), np.nan)
    central_level = np.zeros(len(centres), dtype=int)
    for level in range(first, last+1):
        if not len(cells):
            break
        nside = 2**level
        overlap = np.minimum((cells + 1) / nside, upper[owners]) - np.maximum(cells / nside, lower[owners])
        touch = (overlap > 0).all(axis=1)
        cells, owners = cells[touch], owners[touch]
        if not len(cells):
            break
        weights = np.prod(overlap[touch], axis=1)
        wrapped = cells % nside
        amr = handle[f"amr/level_{level}"]
        rows = 8 * locate_grid_rows(amr, level, wrapped // 2) + (wrapped % 2) @ np.array([1, 2, 4])
        flags = take_cells(amr["son_flag"], rows)
        if not np.isin(flags, (0, 1)).all():
            raise ValueError(f"Level {level} has an unexpected son flag")
        leaf = flags == 0
        if np.any(leaf):
            gas = handle[f"hydro/level_{level}"]
            density, tracer = gas["uold_1"], gas[f"uold_{tracer_density_index}"]
            if any(field.shape != amr["son_flag"].shape for field in (density, tracer)):
                raise ValueError("Gas tracer and AMR cell arrays differ")
            density = take_cells(density, rows[leaf])
            tracer = take_cells(tracer, rows[leaf])
            if np.any(~np.isfinite(density) | ~np.isfinite(tracer) | (density <= 0)):
                raise ValueError("Invalid gas or tracer density")
            fractions = tracer / density
            if np.any((fractions < -1e-7) | (fractions > 1+1e-7)):
                raise ValueError("Tracer fraction outside its physical range")
            tag = np.clip(fractions, 0., 1.)
            targets, weights = owners[leaf], weights[leaf]
            volume += np.bincount(targets, weights=weights, minlength=len(centres))
            masses = density * weights
            gas_mass += np.bincount(targets, weights=masses, minlength=len(centres))
            tracer_mass += np.bincount(targets, weights=tag * masses, minlength=len(centres))
            leaf_count += np.bincount(targets, minlength=len(centres))
            at_centre = (cells[leaf] == np.floor(centres[targets] * nside)).all(axis=1)
            central_fraction[targets[at_centre]] = tag[at_centre]
            central_level[targets[at_centre]] = level
        owners = np.repeat(owners[~leaf], 8)
        cells = (2*cells[~leaf, None, :] + children[None, :, :]).reshape(-1, 3)

    if (not np.allclose(volume, (2*half)**3, rtol=1e-9, atol=0)
            or not np.isfinite(central_fraction).all() or np.any(gas_mass <= 0)):
        raise ValueError("Incomplete or overlapping AMR coverage in tracer aperture")
    return [dict(central_g451_gas_fraction=float(centre), central_amr_level=int(level),
                 g451_gas_aperture=dict(half_width_proper_kpc=float(half_width_kpc),
                                        mass_fraction=float(fraction), native_leaves=int(leaves)))
            for centre, level, fraction, leaves in
            zip(central_fraction, central_level, tracer_mass / gas_mass, leaf_count, strict=True)]


def radial_support(addresses, radii, heights):
    """Count shared leaves within each bend, including hits at different angles."""
    order = np.argsort(radii)
    sorted_r = radii[order]
    if np.any(np.diff(sorted_r) <= 0) or np.unique(heights).size != len(heights):
        raise ValueError("Duplicate ring locations")
    windows = [idx for stride in STRIDES
               for idx in contrast_weights(np.log10(sorted_r), stride)[0]]
    results = []
    for h, height in enumerate(heights):
        # IDs must include the level because row numbering restarts on each level.
        ids = np.unique(addresses[h].reshape(-1, 2), axis=0, return_inverse=True)[1]
        cells = ids.reshape(len(radii), -1)[order]
        for idx in windows:
            left, middle, right = cells[idx]
            repeated = (left == middle) | (middle == right) | (left == right)
            shared = np.isin(middle, np.concatenate((left, right)))
            hits = [len(np.intersect1d(a, b)) for a, b in
                    ((left, middle), (middle, right), (left, right))]
            results.append(dict(height_kpc=float(height), radii_kpc=sorted_r[idx].tolist(),
                                shared_leaves_left_middle=hits[0], shared_leaves_middle_right=hits[1],
                                shared_leaves_left_right=hits[2],
                                middle_azimuths_reusing_flank_leaf=int(shared.sum()),
                                azimuths_with_three_distinct_leaves=int((~repeated).sum()),
                                disjoint_rings=not any(hits)))
    return results


def midplane_rar(ring):
    """Use this snapshot's Newtonian gas and stellar field for the SPARC comparison."""
    from rar_zoom_matched_rar import empirical_log_g

    gbar = ring["newtonian_gas_stars_inward_median_m_s2"]
    result = dict(gravity_residual_dex=None, gas_rotation_residual_dex=None, flags=[])
    if ring["azimuths_in_center_leaf"]:
        result["flags"].append("ring_overlaps_centre_cell")
    if gbar <= 0:
        result["flags"].append("nonpositive_stellar_and_gas_acceleration")
    native = ring["inward_force_median_m_s2"]
    rotation = ring.get("gas_rotation_acceleration_m_s2")
    if native <= 0:
        result["flags"].append("nonpositive_total_radial_acceleration")
    if rotation is None:
        result["flags"].append("gas_rotation_unmeasured")
    elif rotation <= 0:
        result["flags"].append("zero_gas_rotation")
    if gbar > 0 and not ring["azimuths_in_center_leaf"]:
        reference = empirical_log_g(gbar)
        if native > 0:
            result["gravity_residual_dex"] = float(np.log10(native) - reference)
        if rotation is not None and rotation > 0:
            result["gas_rotation_residual_dex"] = float(np.log10(rotation) - reference)
    return result


def ring_directions(normal, azimuths):
    """Return the unit normal and the ordered radial vectors on the ring."""
    normal = np.asarray(normal)
    normal_length = np.linalg.norm(normal)
    if normal.shape != (3,) or azimuths < 4 or not 0 < normal_length < np.inf:
        raise ValueError("Use a nonzero disc normal and at least four azimuths")
    normal = normal / normal_length
    e1 = np.cross(np.eye(3)[np.argmin(np.abs(normal))], normal)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    phi = np.arange(azimuths) * (2 * np.pi / azimuths)
    radial = np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2
    return normal, radial


def measure(snapshot, radii, heights, center, normal, azimuths, *, ideal_gas_systemic_kms=None,
            baryon_grid=None, baryon_anchor_level=None, fixed_source_qumond=False,
            fixed_source_cdm=False, tracer_density_index=None):
    if (fixed_source_qumond or fixed_source_cdm) and baryon_grid is None:
        raise ValueError("A fixed-source force measurement requires a baryon grid")
    if tracer_density_index is not None and ideal_gas_systemic_kms is None:
        raise ValueError("Gas tracer kinematics require the gas velocity frame")
    radii, heights, center, normal = map(np.asarray, (radii, heights, center, normal))
    if not (radii.ndim == heights.ndim == 1 and radii.size and heights.size
            and center.shape == normal.shape == (3,)
            and np.all(np.isfinite(radii) & (radii > 0)) and np.isfinite(heights).all()
            and np.all((0 <= center) & (center < 1)) and np.isfinite(normal).all()):
        raise ValueError("Expected finite ring coordinates, positive radii and a centre in [0, 1)")
    normal, radial = ring_directions(normal, azimuths)
    tangent = np.cross(normal, radial)

    with h5py.File(snapshot, "r") as handle:
        attrs = handle["header"].attrs
        epoch, code_box, box_mpc_h, h0 = [float(np.asarray(attrs[key]).item()) for key in
                                          ("aexp", "boxlen", "boxlen_ini", "h0")]
        if (not np.all(np.isfinite([epoch, code_box, box_mpc_h, h0])) or min(epoch, box_mpc_h, h0) <= 0
                or abs(code_box - 1) > 1e-12 or int(np.asarray(attrs["nboundary"]).item()) != 0):
            raise ValueError("Expected a periodic cosmological unit-box snapshot")
        units = physical_units(snapshot, epoch, box_mpc_h, h0)
        physical_box_kpc, seconds = units.box_kpc, units.time_seconds
        if np.hypot(radii.max(), np.abs(heights).max()) >= physical_box_kpc / 2:
            raise ValueError("Ring samples must fit within half of the physical box width")
        force_unit_si = physical_box_kpc * M_PER_KPC / seconds**2
        displacement = (radii[None, :, None, None] * radial[None, None, :, :]
                        + heights[:, None, None, None] * normal[None, None, None, :])
        positions = (center + displacement.reshape(-1, 3) / physical_box_kpc) % 1
        positions = np.minimum(positions, np.nextafter(1., 0.))
        levelmin, levelmax = [int(np.asarray(attrs[key]).item()) for key in ("levelmin", "nlevelmax")]
        levels, rows, forces = leaf_forces(handle, np.vstack((center, positions)), levelmin, levelmax)

        tracer_density = None
        if ideal_gas_systemic_kms is not None:
            gas = read_gas(handle, levels[1:], rows[1:], take_cells)
            if tracer_density_index is not None:
                tracer_density = np.empty(len(positions))
                for level in np.unique(levels[1:]):
                    selected = levels[1:] == level
                    field = handle[f"hydro/level_{level}/uold_{tracer_density_index}"]
                    if field.shape != handle[f"amr/level_{level}/son_flag"].shape:
                        raise ValueError("Tracer and AMR cell arrays differ")
                    tracer_density[selected] = take_cells(field, rows[1:][selected])

    shape = (len(heights), len(radii), azimuths)
    leaf_addresses = np.column_stack((levels[1:], rows[1:])).reshape(*shape, 2)
    leaf_levels = leaf_addresses[..., 0]
    center_address = (levels[0], rows[0])
    physical_force = (forces[1:] - forces[0]).reshape(*shape, 3) * force_unit_si
    g_radial = -np.sum(physical_force * radial, axis=-1)
    g_tangent = np.sum(physical_force * tangent, axis=-1)
    rings = []
    for i, height in enumerate(heights):
        for j, radius in enumerate(radii):
            level, count = np.unique(leaf_levels[i, j], return_counts=True)
            addresses = leaf_addresses[i, j]
            _, leaf_counts = np.unique(addresses, axis=0, return_counts=True)
            center_samples = np.count_nonzero(np.all(addresses == center_address, axis=1))
            cell = physical_box_kpc / np.exp2(leaf_levels[i, j])
            inward = float(np.median(g_radial[i, j]))
            speed = float(np.sqrt(radius * M_PER_KPC * inward) / 1000) if inward > 0 else None
            rings.append({
                "radius_physical_kpc": float(radius), "height_physical_kpc": float(height),
                "azimuths_by_leaf_level": {str(k): int(n) for k, n in zip(level, count)},
                "distinct_leaf_cells": len(leaf_counts),
                "max_azimuths_in_one_leaf": int(leaf_counts.max()),
                "azimuths_in_center_leaf": int(center_samples),
                "cell_width_physical_min_median_max_kpc": list(map(float, (cell.min(), np.median(cell), cell.max()))),
                "inward_force_median_m_s2": inward,
                "outward_or_zero_force_azimuths": int(np.count_nonzero(g_radial[i, j] <= 0)),
                "radial_force_rms_about_median_m_s2": float(np.sqrt(np.mean((g_radial[i, j] - inward)**2))),
                "tangential_force_rms_m_s2": float(np.sqrt(np.mean(g_tangent[i, j]**2))),
                "force_equivalent_speed_km_s": speed,
            })
    if ideal_gas_systemic_kms is not None:
        unit = physical_box_kpc * M_PER_KPC / seconds / 1000.
        diagnostics = gas_rings(gas, unit, ideal_gas_systemic_kms, radii, radial, tangent, normal, g_radial,
                                heights=heights, tracer_density=tracer_density)
        order = np.argsort(heights)
        stencils = {order[k]: order[k-1:k+2] for k in range(1, len(order)-1)}
        for (i, j), ring, diagnostic in zip(np.ndindex(shape[:2]), rings, diagnostics, strict=True):
            diagnostic["vertical_stencil"] = None
            if i in stencils:
                plane_ids = stencils[i]
                a, b, c = leaf_addresses[plane_ids, j]
                distinct = (np.any(a != b, axis=1) & np.any(b != c, axis=1)
                            & np.any(a != c, axis=1))
                diagnostic["vertical_stencil"] = dict(
                    heights_kpc=heights[plane_ids].tolist(),
                    azimuths_with_three_distinct_leaves=int(distinct.sum()))
            ring["gas"] = diagnostic
            speed = diagnostic["mean_vphi_km_s"]
            ring["gas_rotation_acceleration_m_s2"] = (1000*speed)**2 / (ring["radius_physical_kpc"]*M_PER_KPC)
    result = {"snapshot": str(snapshot.resolve()), "scale_factor": epoch, "center_box": center.tolist(),
            "unit_source": units.source, "physical_box_kpc": physical_box_kpc, "time_unit_seconds": seconds,
            "disc_normal": normal.tolist(), "azimuths_per_ring": azimuths, "rings": rings}

    if baryon_grid is not None:
        from rar_zoom_source import extract, point_forces
        (gas_stars, sinks), cdm, meta = extract(snapshot, center, *baryon_grid,
                                                 anchor_level=baryon_anchor_level, split_sinks=True)
        at = meta["center_grid"] + displacement / meta["cell_kpc"]
        directions = np.broadcast_to(radial, displacement.shape)
        def project(mass, *, solve_qumond=False):
            fields = point_forces(mass, None, meta, at.reshape(-1,3), directions.reshape(-1,3),
                                  baryons_only=not solve_qumond)
            if any(not np.isfinite(values).all() for values in fields.values()):
                raise ValueError("The baryon grid must enclose the centre and all sampled rings")
            return {name: values.reshape(-1, azimuths) for name, values in fields.items()}

        gas_stars_fields = project(gas_stars, solve_qumond=fixed_source_qumond and sinks is None)
        gas_stars_force = gas_stars_fields["baryon"]
        sink_force = np.zeros_like(gas_stars_force) if sinks is None else project(sinks)["baryon"]
        qumond_force = None
        if fixed_source_qumond:
            qumond_force = (gas_stars_fields["qumond"] if sinks is None else
                            project(gas_stars + sinks, solve_qumond=True)["qumond"])
        if fixed_source_cdm:
            cdm_force = (project(cdm)["baryon"] if meta["mass_msun"]["cdm"] > 0.
                         else np.zeros_like(gas_stars_force))
            total_force = gas_stars_force + sink_force + cdm_force
        result["baryon_source"] = meta
        result["baryon_boundary"] = "Periodic source grid with mean density removed"
        for i, (ring, gs, bh) in enumerate(zip(rings, gas_stars_force, sink_force, strict=True)):
            ring["newtonian_gas_stars_inward_median_m_s2"] = float(np.median(gs))
            ring["newtonian_sink_inward_median_m_s2"] = float(np.median(bh))
            ring["newtonian_baryon_inward_median_m_s2"] = float(np.median(gs+bh))
            if fixed_source_cdm:
                ring["newtonian_cdm_inward_median_m_s2"] = float(np.median(cdm_force[i]))
                ring["newtonian_total_inward_median_m_s2"] = float(np.median(total_force[i]))
            if qumond_force is not None:
                ring["fixed_source_qumond_inward_median_m_s2"] = float(np.median(qumond_force[i]))
            if ring["height_physical_kpc"] == 0:
                ring["rar_gas_stars"] = midplane_rar(ring)

    support = radial_support(leaf_addresses, radii, heights)
    result["radial_support"] = support
    if ideal_gas_systemic_kms is not None:
        result["midplane_gas_bends"] = gas_bends(rings)
        plane = {tuple(s["radii_kpc"]): s for s in support if s["height_kpc"] == 0}
        for row in result["midplane_gas_bends"]:
            row["radial_support"] = plane[tuple(row["radii_kpc"])]
        result["ideal_gas"] = dict(gamma=gas[3], systemic_km_s=list(map(float, ideal_gas_systemic_kms)),
                                   weighting="density at equal azimuths", velocity_unit_km_s=unit)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    frame = parser.add_mutually_exclusive_group(required=True)
    frame.add_argument("--center-box", type=float, nargs=3)
    frame.add_argument("--stellar-group-id", type=int, help="First star ID in a spatial stellar association from this snapshot")
    parser.add_argument("--normal", type=float, nargs=3)
    parser.add_argument("--link-kpc", type=float, help="Stellar linking length in proper kpc")
    parser.add_argument("--min-stars", type=int, help="Minimum number of positive-mass stars per association")
    parser.add_argument("--stellar-gas-kinematics", action="store_true",
                        help="Measure ideal Euler gas velocities relative to the selected stellar association")
    parser.add_argument("--baryon-grid", type=int, nargs=2, metavar=("LEVEL","CELLS"),
                        help="Solve for the Newtonian field of gas, stars and physical sinks on a periodic source grid")
    parser.add_argument("--radius-kpc", type=float, nargs="+", required=True)
    parser.add_argument("--height-kpc", type=float, nargs="+", default=(0.,))
    parser.add_argument("--azimuths", type=int, default=64)
    parser.add_argument("--ideal-gas-systemic-kms", type=float, nargs=3, metavar=("VX", "VY", "VZ"),
                        help="Enable ideal Euler gas diagnostics with this peculiar bulk velocity. "
                             "Requires thermal plus kinetic energy only, no MHD or extra energy components.")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    center, normal, systemic = args.center_box, args.normal, args.ideal_gas_systemic_kms
    association = None
    if args.stellar_group_id is None:
        if normal is None or args.link_kpc is not None or args.min_stars is not None or args.stellar_gas_kinematics:
            parser.error("--center-box requires --normal and a manually specified frame")
    else:
        if normal is not None or systemic is not None or args.link_kpc is None or args.min_stars is None:
            parser.error("--stellar-group-id requires --link-kpc and --min-stars and defines its own frame")
        from zoom_stellar_groups import measure as stellar_catalogue
        catalogue = stellar_catalogue(args.snapshot, args.link_kpc, args.min_stars, kinematics=True)
        association = next((g for g in catalogue["groups"] if g["first_star_id"] == args.stellar_group_id), None)
        if association is None:
            parser.error("The snapshot has no qualifying association with the selected first star ID")
        center, motion = association["centre_box"], association["kinematics"]
        if center is None or motion is None or motion["spin_axis"] is None:
            parser.error("The selected stars do not define a periodic centroid and a spin axis")
        normal = motion["spin_axis"]
        if args.stellar_gas_kinematics:
            systemic = motion["bulk_velocity_kms"]
    result = measure(args.snapshot, args.radius_kpc, args.height_kpc, center, normal, args.azimuths,
                     ideal_gas_systemic_kms=systemic, baryon_grid=args.baryon_grid)
    if association is not None:
        result["stellar_frame"] = dict(link_proper_kpc=args.link_kpc, min_stars=args.min_stars, group=association)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
