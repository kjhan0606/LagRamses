"""Compare fixed-source QUMOND with and without the enclosing cosmological field."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.ndimage import map_coordinates

from analyze_qumond_spherical_reference import A0_CGS, G_CGS, fourth_order_force, periodic_poisson
from ramses_snapshot_units import M_PER_KPC, MSUN_G, physical_units
from rar_zoom_ring_forces import measure, ring_directions
from rar_zoom_source import extract, leaf_grid, point_forces


SITES = ("tag", "full")
RADII = np.array([1., 2., 4., 8.])
AZIMUTHS = 64
LAYOUTS = (("base", 3, 128), ("fine", 4, 256), ("wide", 3, 256))
ACCELERATION_TO_SI = 1.e6 / M_PER_KPC


def periodic_cutout(n, start, width):
    """Index the same cubic window across any periodic boundary."""
    if len(start) != 3 or not 0 < width < n:
        raise ValueError("Expected a cube inside a periodic parent grid")
    return np.ix_(*[(axis + np.arange(width)) % n for axis in start])


def exterior_contrast(mass, start, width):
    """Zero the cutout footprint in the periodic parent mass contrast."""
    n = len(mass)
    if mass.shape != (n, n, n):
        raise ValueError("Expected a cubic parent grid")
    inside = periodic_cutout(n, start, width)
    contrast = mass - mass.mean()
    contrast[inside] = 0.
    return contrast, float(mass[inside].sum())


def exterior_vectors(contrast, box_kpc, points_box):
    """Interpolate the complementary Newtonian force on the parent grid."""
    n = len(contrast)
    dx = box_kpc / n
    factor = G_CGS * MSUN_G * 1.e-12 / (M_PER_KPC * dx**3)
    field = fourth_order_force(periodic_poisson(contrast * factor, dx), dx)
    where = (points_box * n - .5).T
    return np.column_stack([map_coordinates(axis, where, order=1, mode="grid-wrap")
                            for axis in field]) * ACCELERATION_TO_SI


def load_parent(snapshot, state, *, refinement=0):
    """Conservatively deposit gas on the parent mesh or a finer uniform mesh."""
    with h5py.File(snapshot, "r") as handle:
        h = handle["header"].attrs
        a, box, h0, om, ob = (float(h[key].item()) for key in
                              ("aexp", "boxlen_ini", "h0", "omega_m", "omega_b"))
        if (h["qumond_force_enabled"].item() != 1 or h["boxlen"].item() != 1
                or h["nboundary"].item() != 0 or h["nstep_coarse"].item() != state["step"]
                or h["qumond_source_generation"].item() != state["step"]
                or handle["particles"]["mass"].size or handle["sinks"].attrs["nsink"].item()
                or state["active_stars"] or not np.isclose(om, ob, rtol=1.e-6, atol=0)):
            raise ValueError("Expected the verified periodic QUMOND checkpoint with gas only")
        np.testing.assert_allclose(a, state["aexp"], rtol=1.e-12, atol=0)
        units = physical_units(snapshot, a, box, h0, om)
        level = int(h["levelmin"].item()) + refinement
        mass = leaf_grid(handle, np.zeros(3, dtype=int), level, 2**level) * units.mass_msun
    return mass, level, units.box_kpc


def compare(snapshot, mass, level, box_kpc, frame):
    centre = np.asarray(frame["xyz_box"])
    _, radial = ring_directions(frame["j_kpc_kms"], AZIMUTHS)
    radial = np.broadcast_to(radial, (len(RADII), AZIMUTHS, 3))
    displacement = RADII[:, None, None] * radial
    parent_points = np.vstack((centre, (centre + displacement.reshape(-1, 3)/box_kpc) % 1))
    native = measure(snapshot, RADII, [0.], centre, frame["j_kpc_kms"], AZIMUTHS)["rings"]
    previous = {row["r_kpc"]: row for row in frame["rings"]}
    np.testing.assert_allclose([row["inward_force_median_m_s2"] for row in native],
                               [previous[r]["inward_m_s2"] for r in RADII], rtol=1.e-10, atol=1.e-26)

    layouts = {}
    exterior = {}
    for name, offset, n in LAYOUTS:
        baryons, dark, meta = extract(snapshot, centre, level+offset, n, anchor_level=level)
        if dark.any() or any(meta["mass_msun"][key] for key in ("stars", "black_holes")):
            raise ValueError("The cutout must contain gas only")
        del dark
        factor = 2**offset
        start = np.asarray(meta["start"])
        if np.any(start % factor) or n % factor:
            raise ValueError("The cutout must align with the parent cells")
        footprint = (tuple(start // factor), n // factor)
        if footprint not in exterior:
            contrast, contained_mass = exterior_contrast(mass, *footprint)
            vectors = exterior_vectors(contrast, box_kpc, parent_points)
            exterior[footprint] = contained_mass, vectors
            del contrast
        contained_mass, vectors = exterior[footprint]
        np.testing.assert_allclose(baryons.sum(), contained_mass, rtol=1.e-10, atol=0)
        np.testing.assert_allclose(meta["physical_box_kpc"], box_kpc, rtol=1.e-12, atol=0)
        external = vectors[0]
        variation = np.linalg.norm(vectors[1:] - external, axis=1).reshape(len(RADII), AZIMUTHS)
        dx = meta["cell_kpc"]
        points = meta["center_grid"] + displacement.reshape(-1, 3)/dx
        directions = radial.reshape(-1, 3)
        zero = point_forces(baryons, None, meta, points, directions)
        applied = point_forces(baryons, None, meta, points, directions, external_newtonian_m_s2=external)
        np.testing.assert_array_equal(zero["baryon"], applied["baryon"])
        arrays = np.stack((zero["baryon"], zero["qumond"], applied["qumond"]))
        if not np.isfinite(arrays).all():
            raise ValueError("Every ring must lie within the sampled cutout")
        fields = arrays.reshape((3, len(RADII), AZIMUTHS))
        medians = np.median(fields, axis=2)
        change_rms = np.sqrt(np.mean((fields[2]-fields[1])**2, axis=1))
        rows = []
        for i, r in enumerate(RADII):
            old = previous[r]
            rows.append(dict(
                radius_proper_kpc=float(r),
                native_resolved=bool(old["centre_hits"] == 0 and r >= 2*old["max_cell_kpc"]),
                distinct_native_leaves=old["distinct_cells"],
                native_qumond_m_s2=old["inward_m_s2"],
                cutout_newtonian_m_s2=float(medians[0, i]),
                cutout_qumond_zero_m_s2=float(medians[1, i]),
                cutout_qumond_external_m_s2=float(medians[2, i]),
                qumond_change_azimuth_rms_m_s2=float(change_rms[i]),
                exterior_max_variation_m_s2=float(variation[i].max()),
            ))
        layouts[name] = dict(cells=n, cell_proper_kpc=dx, width_proper_kpc=n*dx,
                             parent_start=list(map(int, footprint[0])), parent_width=footprint[1],
                             cutout_gas_mass_msun=contained_mass,
                             exterior_centre_m_s2=external.tolist(),
                             exterior_centre_over_a0=float(np.linalg.norm(external)/(A0_CGS*.01)),
                             rings=rows)
    return dict(centre_box=centre.tolist(), layouts=layouts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("measurements", type=Path)
    args = parser.parse_args()
    report = json.loads(args.report.read_text())
    measurements = json.loads(args.measurements.read_text())
    if report["stage"] != "step621" or report["scope"] != "pair":
        raise ValueError("Expected the verified step-621 pair")
    state = report["models"]["q"]
    history = measurements["centre_rings"]["q"]
    frames = {site: history["profiles"][history["selections"][site]] for site in SITES}
    if frames["tag"]["xyz_box"] == frames["full"]["xyz_box"]:
        raise ValueError("The two gas peaks must be distinct")
    mass, level, box_kpc = load_parent(args.snapshot, state)
    result = dict(
        redshift=1/state["aexp"]-1, step=state["step"], snapshot=str(args.snapshot.resolve()),
        active_stars=state["active_stars"], parent_level=level, parent_box_proper_kpc=box_kpc,
        parent_gas_mass_msun=float(mass.sum()), azimuths=AZIMUTHS,
        scope=("Fixed gas sources in periodic cutouts. The parent mean is subtracted before masking "
               "the cutout; the complementary Newtonian vector at the centre enters the QUMOND source "
               "as a constant. Each signed inward force is an azimuthal median in the same gas frame "
               "after subtracting the central acceleration."),
        sites={site: compare(args.snapshot, mass, level, box_kpc, frame) for site, frame in frames.items()},
    )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
