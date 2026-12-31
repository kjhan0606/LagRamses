"""Measure the RAR of stellar associations in the tagged G451 region."""
import argparse
import json
import math
from pathlib import Path

import h5py
import numpy as np

from g451_rar import common_rings, inventory, profile
from rar_zoom_ring_forces import leaf_forces, take_cells

RADII_KPC = (.25, .5, 1., 2., 4., 8.)
PARTICLE_TARGET = 1_000_000
STELLAR_LINK_KPC = 1.
TAG_SLOT = {"l": 18, "q": 19}


def tagged_associations(path, groups, model):
    """Sample the advected gas tracer at each defined stellar centre."""
    framed = [g for g in groups if g["centre_box"] is not None and
              g["kinematics"] and g["kinematics"]["spin_axis"] is not None]
    if not framed:
        return []
    points = np.array([g["centre_box"] for g in framed])
    if not np.all(np.isfinite(points) & (0 <= points) & (points < 1)):
        raise ValueError("Invalid stellar centre")
    with h5py.File(path, "r") as f:
        h = f["header"].attrs
        lower, upper = (h[k].item() for k in ("levelmin", "nlevelmax"))
        levels, rows, _ = leaf_forces(f, points, lower, upper)
        fraction = np.empty(len(rows))
        for level in np.unique(levels):
            uses = levels == level
            gas = f[f"hydro/level_{level}"]
            rho = take_cells(gas["uold_1"], rows[uses])
            tag = take_cells(gas[f"uold_{TAG_SLOT[model]}"], rows[uses])
            if np.any(~np.isfinite(rho) | ~np.isfinite(tag) | (rho <= 0)):
                raise ValueError("Invalid tracer cell density")
            fraction[uses] = tag / rho
        if np.any((fraction < -1e-7) | (fraction > 1+1e-7)):
            raise ValueError("Tracer fraction outside its physical range")
    return [dict(first_star_id=g["first_star_id"], stars=g["stars"],
                 stellar_mass_msun=g["stellar_mass_msun"], centre_box=g["centre_box"],
                 central_g451_gas_fraction=float(frac), central_amr_level=int(level))
            for g, frac, level in zip(framed, fraction, levels, strict=True)]


def choose(associations):
    within = [g for g in associations if g["central_g451_gas_fraction"] > .5]
    return min(within, key=lambda g: (-g["stellar_mass_msun"], g["first_star_id"])) if within else None


def particle_counts(path, centre, box_kpc, radius_kpc):
    """Count resolution particles within the largest measured proper radius."""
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
    useful = stars + finest_dm
    return dict(radius_proper_kpc=radius_kpc, positive_mass_stars=stars,
                dark_matter_particles=n_dm, finest_mass_dark_matter_particles=finest_dm,
                finest_dark_matter_particle_mass_code=min_mass if math.isfinite(min_mass) else None,
                resolved_particle_count=useful, reference_particle_count=PARTICLE_TARGET,
                reaches_reference_particle_count=useful >= PARTICLE_TARGET)


def paired_epoch(paths, measurements, *, radii=RADII_KPC, size=128):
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
    level = min(21, math.floor(math.log2(box*size/(3*max(radii)))))
    if not 1 <= level <= 21 or size*2 > 2**level:
        raise ValueError("The three source grids must fit within the periodic box")

    output = {}
    for m, cat in stages.items():
        enrolled = tagged_associations(paths[m], cat["groups"], m)
        chosen = choose(enrolled)
        row = profile(paths[m], cat, None if chosen is None else chosen["first_star_id"],
                      radii, level, size, 64)
        row["stellar_centres"] = enrolled
        if chosen is None and cat["groups"]:
            row["status"] = "no_stellar_frame_in_g451_tracer" if enrolled else "no_stellar_frame"
        elif chosen is not None:
            row["selected"] = chosen
            row["particle_aperture"] = particle_counts(paths[m], chosen["centre_box"],
                                                       cat["physical_box_kpc"], max(radii))
        output[m] = row
    common = common_rings(output)
    associated = all("particle_aperture" in row for row in output.values())
    sampled = associated and all(row["particle_aperture"]["reaches_reference_particle_count"]
                                 for row in output.values())
    return dict(stage=measurements["stage"], aexp=stages["l"]["scale_factor"],
                proper_radii_kpc=list(radii), grid=dict(base_level=level, base_cells=size),
                models=output, common_streaming_rings=common,
                meets_reference_particle_count=sampled,
                scope="Independent stellar associations centred within the G451 gas tracer in each cosmology.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("snapshots", type=Path)
    cli.add_argument("report", type=Path)
    args = cli.parse_args()
    stage, left, right = args.snapshots.read_text().split()
    info = json.loads(args.report.read_text())
    if info["stage"] != stage or info["scope"] != "pair":
        raise ValueError("Expected the verified paired analysis")
    report = paired_epoch({"l": Path(left), "q": Path(right)}, info)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__=="__main__":
    main()
