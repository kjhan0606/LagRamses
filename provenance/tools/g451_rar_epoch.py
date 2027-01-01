"""Measure the RAR of stellar associations in the tagged G451 region."""
import argparse
import json
import math
from pathlib import Path

import h5py
import numpy as np

from g451_rar import FIXED_SOURCE_SCOPE, common_rings, inventory, profile
from g451_rotation_extent import stellar_streaming
from rar_zoom_ring_forces import tracer_apertures

RADII_KPC = (.25, .5, 1., 2., 4., 8.)
L13_RADII_KPC = (*RADII_KPC, 12., 16., 20.87)
STELLAR_LINK_KPC = 1.
TAG_SLOT = {"l": 18, "q": 19}


def tagged_associations(path, groups, model, box_kpc):
    """Measure the advected G451 gas around each defined stellar centre."""
    framed = [g for g in groups if g["centre_box"] is not None and
              g["kinematics"] and g["kinematics"]["spin_axis"] is not None]
    if not framed:
        return []
    with h5py.File(path, "r") as f:
        tracer = tracer_apertures(f, [g["centre_box"] for g in framed], box_kpc, TAG_SLOT[model])
    return [dict(first_star_id=g["first_star_id"], stars=g["stars"],
                 stellar_mass_msun=g["stellar_mass_msun"], centre_box=g["centre_box"], **row)
            for g, row in zip(framed, tracer, strict=True)]


def choose(associations):
    within = [g for g in associations if g["g451_gas_aperture"]["mass_fraction"] > .5]
    return min(within, key=lambda g: (-g["stellar_mass_msun"], g["first_star_id"])) if within else None


def particle_counts(path, centre, box_kpc, radius_kpc):
    """Count each particle population within the largest measured proper radius."""
    radius = radius_kpc / box_kpc
    if not 0 < radius < .5:
        raise ValueError("Invalid spherical aperture")
    centre = np.asarray(centre, dtype=float)
    with h5py.File(path, "r") as f:
        p = f["particles"]
        n = p.attrs["npart_total"].item()
        fields = ("ptypep", "mass", "x_1", "x_2", "x_3")
        if any(p[k].shape != (n,) for k in fields):
            raise ValueError("Invalid particle fields")
        stars, dm = 0, []
        min_mass = math.inf
        for start in range(0, n, 262144):
            sl = slice(start, start+262144)
            species, mass = p["ptypep"][sl], p["mass"][sl]
            if not np.all(np.isin(species, (0, 1, 2)) & np.isfinite(mass) & (mass >= 0)):
                raise ValueError("Invalid particle inventory")
            if np.any(species == 0):
                smallest = float(np.min(mass[species == 0]))
                if smallest <= 0:
                    raise ValueError("Invalid dark matter mass")
                min_mass = min(min_mass, smallest)
            xyz = np.column_stack([p[k][sl] for k in fields[2:]])
            if not np.all(np.isfinite(xyz)&(xyz >= 0)&(xyz <= 1)):
                raise ValueError("Invalid particle position")
            dx = (xyz - centre + .5) % 1. - .5
            inside = np.einsum("ij,ij->i", dx, dx) <= radius**2
            local = mass[inside & (species == 0)]
            if local.size:
                dm.append(local)
            stars += int(np.count_nonzero(inside & (species == 1) & (mass > 0)))
    n_dm = sum(len(chunk) for chunk in dm)
    finest_dm = sum(int(np.count_nonzero(np.isclose(chunk, min_mass, rtol=1e-6, atol=0.)))
                    for chunk in dm)
    return dict(radius_proper_kpc=radius_kpc, positive_mass_stars=stars,
                dark_matter_particles=n_dm, finest_mass_dark_matter_particles=finest_dm,
                finest_dark_matter_particle_mass_code=min_mass if math.isfinite(min_mass) else None)


def source_level(box, outer_radius, size):
    # Leave a margin between the outermost ring and the edge of the cutout.
    return min(21, math.floor(math.log2(box*size/(3*outer_radius))))


def inner_profile(path, cat, chosen, full, radii, level, size, count, *, tracer_density_index):
    """Replace the unresolved source estimate while keeping the native momentum stencil."""
    inner = profile(path, cat, chosen["first_star_id"], radii, level, size, 64,
                    tracer_density_index=tracer_density_index, include_vertical_momentum=False)
    overlap = []
    source_fields = ("g_bar", "g_sink", "residuals_dex", "fixed_source_qumond_acceleration_m_s2",
                     "fixed_source_qumond_residual_dex", "flags")
    native_fields = ("radius_kpc", "vphi_kms", "vc_kms", "vc_relative_kms", "vr_rms_kms", "vr_mean_proper_kms",
                     "vr_rms_peculiar_kms", "vr_mean_peculiar_kms", "hubble_speed_kms", "sigma_phi_kms",
                     "largest_cell_proper_kpc", "azimuths_in_center_leaf",
                     "native_leaves", "g_grav", "g_grav_relative_m_s2", "background_inward_m_s2", "g_rot", "gas_tracer")
    for i, local in enumerate(inner["rings"]):
        wider = full["rings"][i]
        if any(local[key] != wider[key] for key in native_fields):
            raise ValueError("Changing the source cutout changed a native ring measurement")
        fields = source_fields + tuple(key for key in (
            "fixed_source_newtonian_baryon_acceleration_m_s2",
            "fixed_source_newtonian_total_acceleration_m_s2") if key in wider)
        reference = {key: wider[key] for key in fields}
        if i < count:
            local.update(source_window="inner", full_source_reference=reference,
                         radial_momentum=wider["radial_momentum"])
            full["rings"][i] = local
        else:
            overlap.append(dict(radius_kpc=local["radius_kpc"], full=reference,
                                inner={key: local[key] for key in fields}))
    full.update(inner_sources=inner["sources"], source_window_overlap=overlap)


def original_apertures(paths, report):
    """Flag enclosed coarse CDM at the selected stellar centre in the original L12 pair."""
    # The matched L12 and L13 analysis has its own four-profile census.
    from g451_radial_purity import particle_profile

    if report["stage"] != "step621" and not report["stage"].startswith("z"):
        raise ValueError("Expected an original G451 output")
    for model, row in report["models"].items():
        if "selected" not in row:
            if row["rings"]:
                raise ValueError("Rings without a selected stellar centre")
            continue
        census = particle_profile(paths[model], model, 12, report)
        for ring, sphere in zip(row["rings"], census["apertures"], strict=True):
            if ring["radius_kpc"] != sphere["radius_kpc"]:
                raise ValueError("Particle and rotation radii disagree")
            if sphere["coarse_cdm_count"]:
                ring["flags"] = sorted(set(ring["flags"]) | {"enclosed_coarse_cdm"})
        row["particle_profile"] = census


def paired_epoch(paths, measurements, *, radii=RADII_KPC, size=128, original=False):
    radii = np.asarray(radii, dtype=float)
    if (radii.ndim != 1 or radii.size < 3 or not np.isfinite(radii).all()
            or radii[0] <= 0 or not (np.diff(radii) > 0).all()):
        raise ValueError("Expected at least three increasing positive radii")
    stages = {}
    states = measurements["models"]
    for m, path in paths.items():
        cat = inventory(path, m, STELLAR_LINK_KPC, 2)
        state = states[m]
        if (not math.isclose(cat["scale_factor"], state["aexp"], rel_tol=1e-11)
                or cat["positive_mass_stars"] + cat["zero_mass_stars"] != state["active_stars"]):
            raise ValueError("Stellar census or epoch disagrees with the paired analysis")
        stages[m] = cat
    for key in ("scale_factor", "h0", "box_mpc_h", "omega_b", "physical_box_kpc"):
        if not math.isclose(stages["l"][key], stages["q"][key], rel_tol=1e-7):
            raise ValueError("Unmatched "+key)

    box = min(cat["physical_box_kpc"] for cat in stages.values())
    level = source_level(box, radii[-1], size)
    if not 1 <= level <= 21 or size*2 > 2**level:
        raise ValueError("The three source grids must fit within the periodic box")
    full_cell = box / 2**level
    count = int(np.searchsorted(radii, 2*full_cell))
    # Include resolvable rings in both windows for a source-extent comparison.
    inner_radii = radii[:max(3, count+1)]
    inner_level = source_level(box, inner_radii[-1], size) if count else level
    grid = dict(base_level=level, base_cells=size, base_cell_kpc=full_cell)
    if inner_level > level:
        grid["inner"] = dict(base_level=inner_level, base_cell_kpc=box/2**inner_level,
                             measured_radii_kpc=inner_radii.tolist(),
                             adopted_radii_kpc=radii[:count].tolist())

    output = {}
    for m, cat in stages.items():
        enrolled = tagged_associations(paths[m], cat["groups"], m, cat["physical_box_kpc"])
        chosen = choose(enrolled)
        row = profile(paths[m], cat, None if chosen is None else chosen["first_star_id"],
                      radii, level, size, 64, tracer_density_index=TAG_SLOT[m])
        row["stellar_centres"] = enrolled
        if chosen is None and cat["groups"]:
            row["status"] = "no_stellar_frame_in_g451_tracer" if enrolled else "no_stellar_frame"
        elif chosen is not None:
            row["selected"] = chosen
            for ring in row["rings"]:
                ring["source_window"] = "full"
            if "inner" in grid:
                inner_profile(paths[m], cat, chosen, row, inner_radii, inner_level, size, count,
                              tracer_density_index=TAG_SLOT[m])
            row["particle_aperture"] = particle_counts(paths[m], chosen["centre_box"],
                                                       cat["physical_box_kpc"], radii[-1])
        output[m] = row
    if original:
        original_apertures(paths, dict(stage=measurements["stage"], aexp=stages["l"]["scale_factor"],
                                       proper_radii_kpc=radii.tolist(), models=output))
    common = common_rings(output)
    source_windows = {ring["radius_kpc"]:ring["source_window"] for ring in output["l"]["rings"]}
    for ring in common:
        ring["source_window"] = source_windows[ring["radius_kpc"]]
    result = dict(stage=measurements["stage"], aexp=stages["l"]["scale_factor"],
                  proper_radii_kpc=radii.tolist(), grid=grid,
                  models=output, common_streaming_rings=common,
                  native_streaming_radii_kpc={m: [r["radius_kpc"] for r in row["rings"] if not r["flags"]]
                                              for m, row in output.items()},
                  fixed_source_scope=FIXED_SOURCE_SCOPE,
                  gas_tracer_scope=("The two density weights sample the same peculiar cell velocities in the stellar "
                                    "midplane. The tagged weight follows gas advected from the initial G451 mask."),
                  scope=("Independent stellar associations with a majority of G451 tracer gas "
                         "within a cube of side 2 proper kpc centred on each stellar centroid."))
    result["stellar_frame_gas_rotation"] = stellar_streaming(result)
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("snapshots", type=Path)
    cli.add_argument("report", type=Path)
    args = cli.parse_args()
    stage, left, right = args.snapshots.read_text().split()
    info = json.loads(args.report.read_text())
    if info["stage"] != stage or info["scope"] != "pair":
        raise ValueError("Expected the verified paired analysis")
    report = paired_epoch({"l": Path(left), "q": Path(right)}, info,
                          radii=L13_RADII_KPC, original=True)
    report["particle_scope"] = ("A positive enclosed coarse CDM count excludes a Lambda CDM ring from "
                                "the RAR. Gas rotation is measured independently. Zero enclosed coarse "
                                "particles cannot exclude tides from outside the sphere.")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__=="__main__":
    main()
