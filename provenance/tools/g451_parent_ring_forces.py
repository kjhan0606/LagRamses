"""Resolve G451 ring forces with the full periodic parent density."""
import argparse
import json
import os
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.fft import set_workers
from scipy.ndimage import map_coordinates

from analyze_qumond_spherical_reference import A0_CGS
from g451_ring_environment import AZIMUTHS, SITES, exterior_contrast, load_parent, periodic_cutout
from peak_uniform_force import forces, periodic_acceleration
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_ring_forces import measure, ring_directions

RADII = np.array([1., 2., 4., 8., 12., 16.])
A0_SI = A0_CGS * .01


def field_vectors(field, points_box):
    """Sample a cell-centred periodic field at the centre and on the rings."""
    where = (points_box * field.shape[1] - .5).T
    return np.column_stack([map_coordinates(axis, where, order=1, mode="grid-wrap")
                            for axis in field])


def inward_relative(vectors, radial):
    offset = (vectors[1:] - vectors[0]).reshape(radial.shape)
    return -np.sum(offset * radial, axis=-1)


def project(field, points_box, radial):
    """Interpolate a cell-centred periodic field and subtract the central value."""
    return inward_relative(field_vectors(field, points_box), radial)


def parent_poisson_scale(snapshot):
    """Convert mass per unit-box volume to the executable's Poisson source in SI."""
    with h5py.File(snapshot, "r") as handle:
        header = handle["header"].attrs
        a, box, h0, om = (float(header[key].item()) for key in ("aexp", "boxlen_ini", "h0", "omega_m"))
    units = physical_units(snapshot, a, box, h0, om)
    acceleration_unit = units.box_kpc*M_PER_KPC / units.time_seconds**2
    return 1.5 * om * a * acceleration_unit / units.mass_msun


def solve_samples(contrast, poisson_scale, geometry, *, external=None, return_extra=False):
    """Use the face-based QUMOND source and sample both fields in SI units."""
    # The unit-box density contrast is mass contrast divided by cell volume.
    rhs = contrast * (poisson_scale * len(contrast)**3)
    rhs -= rhs.mean()
    newton, qumond, err_n, err_q, *extra = forces(rhs, A0_SI, external=external, return_extra=return_extra)
    result = {}
    for site, (points, radial) in geometry.items():
        vectors = field_vectors(newton, points)
        result[site] = dict(newtonian=inward_relative(vectors, radial), newtonian_vectors=vectors,
                            qumond=project(qumond, points, radial))
    return result, dict(newtonian=float(err_n), qumond=float(err_q)), *extra


def site_geometry(snapshot, box_kpc, frames, reference=None):
    geometry, natives = {}, {}
    for name, frame in frames.items():
        center = np.asarray(frame["xyz_box"])
        if reference is not None:
            np.testing.assert_array_equal(center, reference[name]["centre_box"])
        _, radial = ring_directions(frame["j_kpc_kms"], AZIMUTHS)
        directions = np.broadcast_to(radial, (len(RADII), AZIMUTHS, 3))
        offsets = RADII[:, None, None] * directions
        positions = np.vstack((center, (center+offsets.reshape(-1, 3)/box_kpc) % 1))
        geometry[name] = positions, directions
        native = measure(snapshot, RADII, [0.], center, frame["j_kpc_kms"], AZIMUTHS)["rings"]
        old = {row["r_kpc"]: row["inward_m_s2"] for row in frame["rings"]}
        for row in native:
            radius = row["radius_physical_kpc"]
            if radius in old:
                np.testing.assert_allclose(row["inward_force_median_m_s2"], old[radius],
                                           rtol=1.e-10, atol=1.e-26)
        natives[name] = native
    return geometry, natives


def sample_source_partition(source, start, width, geometry):
    """Project the residual effective source inside and outside the cutout."""
    window = periodic_cutout(len(source), start, width)
    inside_source = np.zeros_like(source)
    inside_source[window] = source[window]
    points, radial = geometry
    inside_field, inside_error = periodic_acceleration(inside_source)
    inside = project(inside_field, points, radial)
    del inside_field
    outside_source = source - inside_source
    del inside_source
    outside_field, outside_error = periodic_acceleration(outside_source)
    outside = project(outside_field, points, radial)
    return dict(inside=inside, outside=outside), dict(inside=inside_error, outside=outside_error)


def ring_table(full, inside, outside, native, spacing, previous, *, uniform=None, partition=None):
    np.testing.assert_allclose(full["newtonian"], inside["newtonian"]+outside["newtonian"],
                               rtol=0., atol=1.e-22)
    fields = dict(full_newtonian=full["newtonian"], full_qumond=full["qumond"],
                  interior_newtonian=inside["newtonian"], interior_qumond=inside["qumond"],
                  exterior_newtonian=outside["newtonian"], exterior_qumond=outside["qumond"],
                  qumond_nonadditive=full["qumond"]-inside["qumond"]-outside["qumond"])
    if uniform is not None:
        np.testing.assert_array_equal(uniform["newtonian"], inside["newtonian"])
        uniform_response = uniform["qumond"] - inside["qumond"]
        remainder = fields["qumond_nonadditive"] - uniform_response
        vectors = outside["newtonian_vectors"]
        variation = np.linalg.norm(vectors[1:] - vectors[0], axis=1).reshape(uniform_response.shape)
        fields.update(interior_qumond_with_uniform_exterior=uniform["qumond"],
                      qumond_uniform_response=uniform_response,
                      qumond_nonadditive_minus_uniform_response=remainder)
    if partition is not None:
        np.testing.assert_allclose(partition["inside"] + partition["outside"], remainder,
                                   rtol=1.e-8, atol=1.e-22)
        fields.update(uniform_remainder_from_inside_source=partition["inside"],
                      uniform_remainder_from_outside_source=partition["outside"])
    table = []
    for i, row in enumerate(native):
        radius = row["radius_physical_kpc"]
        medians = {key: float(np.median(values[i])) for key, values in fields.items()}
        inner = previous.get(radius)
        table.append(dict(
            radius_proper_kpc=radius, radius_in_parent_cells=radius/spacing,
            parent_resolved=bool(radius >= 2*spacing),
            native_amr_resolved=bool(radius >= 2*row["cell_width_physical_min_median_max_kpc"][2]
                                     and row["azimuths_in_center_leaf"] == 0),
            native_distinct_leaves=row["distinct_leaf_cells"],
            native_qumond_m_s2=row["inward_force_median_m_s2"],
            cutout_uniform_external_qumond_m_s2=(None if inner is None else inner["cutout_qumond_external_m_s2"]),
            inward_median_m_s2=medians,
            full_qumond_outward_azimuth_fraction=float(np.mean(full["qumond"][i] < 0)),
            nonadditive_rms_m_s2=float(np.sqrt(np.mean(fields["qumond_nonadditive"][i]**2))),
        ))
        if uniform is not None:
            remainder_rms = float(np.sqrt(np.mean(remainder[i]**2)))
            nonlinear_rms = table[-1]["nonadditive_rms_m_s2"]
            table[-1].update(
                exterior_newtonian_max_variation_m_s2=float(variation[i].max()),
                uniform_response_rms_m_s2=float(np.sqrt(np.mean(uniform_response[i]**2))),
                nonadditive_minus_uniform_rms_m_s2=remainder_rms,
                nonadditive_minus_uniform_relative_rms=(remainder_rms / nonlinear_rms if nonlinear_rms else None),
            )
        if partition is not None:
            table[-1]["uniform_remainder_source_rms_m_s2"] = {
                part: float(np.sqrt(np.mean(samples[i]**2))) for part, samples in partition.items()}
    closure = float(np.max(np.abs(full["newtonian"]-inside["newtonian"]-outside["newtonian"])))
    return table, closure


def solve_parent(snapshot, mass, box_kpc, frames, layouts, *, reference=None, include_uniform=False,
                 split_phantom=False):
    """Use one periodic mesh for the complete density and each complementary split."""
    samples, natives = site_geometry(snapshot, box_kpc, frames, reference)
    spacing = box_kpc/len(mass)
    poisson_scale = parent_poisson_scale(snapshot)
    mean = mass.mean()
    print(f"Solving the full {len(mass)}^3 parent", file=sys.stderr, flush=True)
    if split_phantom and not include_uniform:
        raise ValueError("The source split requires the uniform exterior comparison")
    full, residual, *full_extra = solve_samples(mass-mean, poisson_scale, samples, return_extra=split_phantom)
    sites = {}
    for name, layout in layouts.items():
        start, width = layout["parent_start"], layout["parent_width"]
        contrast, inside_mass = exterior_contrast(mass, start, width)
        if "cutout_gas_mass_msun" in layout:
            np.testing.assert_allclose(inside_mass, layout["cutout_gas_mass_msun"], rtol=1.e-10, atol=0)
        geometry = {name: samples[name]}
        print(f"Splitting the {len(mass)}^3 parent at {name}", file=sys.stderr, flush=True)
        outside, outside_residual, *outside_extra = solve_samples(
            contrast, poisson_scale, geometry, return_extra=split_phantom)
        interior = mass-mean
        interior -= contrast
        del contrast
        inside, inside_residual = solve_samples(interior, poisson_scale, geometry)
        uniform = None
        partition = None
        if include_uniform:
            exterior_centre = outside[name]["newtonian_vectors"][0]
            uniform, uniform_residual, *uniform_extra = solve_samples(
                interior, poisson_scale, geometry, external=exterior_centre, return_extra=split_phantom)
        del interior
        if split_phantom:
            # Full minus exterior minus uniform-interior cancels the ordinary
            # density. The remaining source adds linearly in the second solve.
            source = outside_extra.pop()
            np.subtract(full_extra[0], source, out=source)
            source -= uniform_extra.pop()
            partition, partition_residual = sample_source_partition(source, start, width, samples[name])
            del source
        earlier = {r["radius_proper_kpc"]: r for r in layout.get("rings", ())}
        rows, closure = ring_table(full[name], inside[name], outside[name], natives[name], spacing, earlier,
                                   uniform=uniform[name] if uniform is not None else None, partition=partition)
        sites[name] = dict(centre_box=frames[name]["xyz_box"], cutout_width_proper_kpc=width*spacing,
                           cutout_gas_mass_msun=inside_mass, exterior_residual=outside_residual,
                           interior_residual=inside_residual, newtonian_linearity_max_m_s2=closure,
                           rings=rows)
        if uniform is not None:
            sites[name].update(exterior_newtonian_centre_m_s2=exterior_centre.tolist(),
                               interior_uniform_exterior_residual=uniform_residual)
        if partition is not None:
            sites[name]["uniform_remainder_source_poisson_residual"] = partition_residual
            target = full[name]["qumond"] - outside[name]["qumond"] - uniform[name]["qumond"]
            sites[name]["uniform_remainder_source_closure_m_s2"] = float(
                np.max(np.abs(partition["inside"] + partition["outside"] - target)))
    result = dict(cells=len(mass), cell_proper_kpc=spacing, poisson_scale=poisson_scale,
                  full_residual=residual, sites=sites)
    if frames.keys() != layouts.keys():
        result["unsplit_sites"] = {
            name: [dict(radius_proper_kpc=float(radius), parent_resolved=bool(radius >= 2*spacing),
                        native_qumond_m_s2=native["inward_force_median_m_s2"],
                        full_qumond_m_s2=float(np.median(forces_on_ring)))
                   for radius, native, forces_on_ring in zip(RADII, natives[name], full[name]["qumond"], strict=True)]
            for name in frames if name not in layouts
        }
    return result


def compare(snapshot, state, old, frames, refinement, *, include_uniform=False, split_phantom=False):
    mass, level, box_kpc = load_parent(snapshot, state, refinement=refinement)
    if level != old["parent_level"]+refinement:
        raise ValueError("The parent mesh level disagrees with the earlier cutout calculation")
    np.testing.assert_allclose(box_kpc, old["parent_box_proper_kpc"], rtol=1.e-12, atol=0)
    np.testing.assert_allclose(mass.sum(), old["parent_gas_mass_msun"], rtol=1.e-10, atol=0)
    layouts = {}
    for name in SITES:
        layout = old["sites"][name]["layouts"]["base"]
        layouts[name] = dict(layout, parent_start=np.asarray(layout["parent_start"])*2**refinement,
                             parent_width=layout["parent_width"]*2**refinement)
    return solve_parent(snapshot, mass, box_kpc, frames, layouts, reference=old["sites"],
                        include_uniform=include_uniform, split_phantom=split_phantom)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("measurements", type=Path)
    parser.add_argument("cutout", type=Path)
    parser.add_argument("--uniform-exterior", action="store_true",
                        help="Repeat the interior solve with the exterior Newtonian acceleration at the centre")
    parser.add_argument("--split-exterior-response", action="store_true",
                        help="Localize the uniform exterior approximation error in the effective source")
    args = parser.parse_args()
    include_uniform = args.uniform_exterior or args.split_exterior_response
    report = json.loads(args.report.read_text())
    measurements = json.loads(args.measurements.read_text())
    cutout = json.loads(args.cutout.read_text())
    state = report["models"]["q"]
    if (report["stage"] != "step621" or report["scope"] != "pair" or cutout["step"] != state["step"]
            or Path(cutout["snapshot"]) != args.snapshot.resolve() or cutout["active_stars"] != 0):
        raise ValueError("Expected the same verified gas-only QUMOND checkpoint as the cutout calculation")
    history = measurements["centre_rings"]["q"]
    frames = {site: history["profiles"][history["selections"][site]] for site in SITES}
    meshes = {}
    with set_workers(int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))):
        for refinement in (0, 1):
            count = 2**(cutout["parent_level"]+refinement)
            print(f"Depositing the gas on a {count}^3 mesh", file=sys.stderr, flush=True)
            meshes[str(count)] = compare(args.snapshot, state, cutout, frames, refinement,
                                         include_uniform=include_uniform, split_phantom=args.split_exterior_response)
    result = dict(
        snapshot=str(args.snapshot.resolve()), redshift=cutout["redshift"], step=state["step"],
        active_stars=cutout["active_stars"], azimuths=AZIMUTHS,
        scope=("Face-based QUMOND on the full periodic parent. The interior and exterior sources use "
               "the same mask and the same parent density mean. Each signed ring median uses the "
               "acceleration relative to the gas peak. The nonadditive term is formed at each azimuth "
               "before taking the median."),
        meshes=meshes,
    )
    if include_uniform:
        result["uniform_exterior_scope"] = (
            "The interior source is unchanged. The exterior Newtonian vector at the centre enters "
            "the uniform solve. The azimuthal residual is the full nonadditive term minus the "
            "uniform response."
        )
    if args.split_exterior_response:
        result["uniform_remainder_source_scope"] = (
            "The second Poisson solve separates the effective source of the uniform exterior "
            "approximation error by the original cutout. Each part uses the same periodic "
            "zero-mode convention. The accelerations add at each azimuth."
        )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
