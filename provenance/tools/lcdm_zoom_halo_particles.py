"""Count CDM mass classes within a catalogued halo in one lagRamses HDF5 snapshot."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from ramses_snapshot_units import physical_units

CHUNK_SIZE = 500_000
PTYPE_STAR = 1
PTYPE_DM = 0  # Native cuRamses/lagRamses ptypep, not the RAMSES FAM_DM field.
CDM_TARGET = 1_000_000


def inventory(snapshot, center_box, r200c_kpc, expected_a, fine_mass_code, *, science_radii_kpc=()):
    center_box = np.asarray(center_box, dtype=np.float64)
    if center_box.shape != (3,) or not np.all((0 <= center_box) & (center_box < 1)):
        raise ValueError("Expected three halo-centre coordinates in [0, 1) in the snapshot frame")
    inputs = np.array([r200c_kpc, expected_a, fine_mass_code])
    if not np.all(np.isfinite(inputs) & (inputs > 0)):
        raise ValueError("Radius, scale factor and finest CDM mass must be finite and positive")

    science_radii = np.asarray(science_radii_kpc, dtype=np.float64)
    if (science_radii.ndim != 1 or not np.all(np.isfinite(science_radii) & (science_radii > 0))
            or len(np.unique(science_radii)) != len(science_radii)):
        raise ValueError("Science aperture radii must be finite, positive and unique")

    with h5py.File(snapshot, "r") as handle:
        attrs = handle["header"].attrs
        epoch, code_box, width_mpc_h, h0, omega_m = [float(np.asarray(attrs[key]).item())
                                                    for key in ("aexp", "boxlen", "boxlen_ini", "h0", "omega_m")]
        if not np.all(np.isfinite([epoch, code_box, width_mpc_h, h0, omega_m])):
            raise ValueError("Snapshot has nonfinite cosmological units")
        if (abs(epoch - expected_a) > 1e-6 or abs(code_box - 1) > 1e-12
                or min(epoch, width_mpc_h, h0, omega_m) <= 0):
            raise ValueError("Expected the given epoch and a periodic cosmological unit-box snapshot")
        units = physical_units(snapshot, epoch, width_mpc_h, h0, omega_m)
        radius_kpc = np.arange(1, 4) * r200c_kpc
        all_radii_box = np.r_[radius_kpc, science_radii] / units.box_kpc
        if all_radii_box.max() >= 0.5:
            raise ValueError("All apertures must fit within half the physical box width")
        mass_unit = units.mass_msun

        particles = handle["particles"]
        particle_count = len(particles["mass"])
        fields = [particles[name] for name in ("mass", "ptypep", "x_1", "x_2", "x_3")]
        if any(field.shape != (particle_count,) for field in fields) or particles["ptypep"].dtype.kind not in "iu":
            raise ValueError("Unexpected native particle datasets")
        counts = np.zeros((len(all_radii_box), 3), dtype=np.int64)
        masses = np.zeros((len(all_radii_box), 3))
        star_mass_squared = np.zeros(len(all_radii_box))
        cdm_count = 0
        nearest_coarse_box = np.inf
        for start in range(0, particle_count, CHUNK_SIZE):
            block = slice(start, min(start + CHUNK_SIZE, particle_count))
            species = particles["ptypep"][block]
            track = species == PTYPE_DM
            if science_radii.size:
                track |= species == PTYPE_STAR
            if not track.any():
                continue
            cdm = species[track] == PTYPE_DM
            star = ~cdm
            cdm_count += np.count_nonzero(cdm)
            mass = np.asarray(particles["mass"][block][track], dtype=np.float64)
            fine = cdm & np.isclose(mass, fine_mass_code, rtol=1e-5, atol=0)
            coarse = cdm & ~fine
            xyz = np.column_stack([particles[f"x_{axis}"][block][track] for axis in (1, 2, 3)])
            if (not np.all(np.isfinite(mass) & (mass > 0)) or np.any(mass[coarse] <= fine_mass_code)
                    or not np.all((0 <= xyz) & (xyz <= 1))):
                raise ValueError("Invalid particle mass class or periodic position")
            delta = (xyz - center_box + 0.5) % 1 - 0.5
            distance = np.linalg.norm(delta, axis=1)
            nearest_coarse_box = min(nearest_coarse_box, distance[coarse].min(initial=np.inf))
            for index, limit in enumerate(all_radii_box):
                inside = distance <= limit
                for mass_class, mask in enumerate((inside & fine, inside & coarse, inside & star)):
                    counts[index, mass_class] += np.count_nonzero(mask)
                    masses[index, mass_class] += mass[mask].sum()
                star_mass_squared[index] += np.square(mass[inside & star]).sum()

    if counts[0, :2].sum() == 0:
        raise ValueError("The supplied R200c sphere contains no CDM particles")
    apertures = []
    for multiple, (radius, (fine_count, coarse_count), (fine_mass, coarse_mass)) in enumerate(
        zip(radius_kpc, counts[:3, :2], masses[:3, :2]), start=1
    ):
        apertures.append({
            "r200c_multiple": multiple, "radius_physical_kpc": float(radius),
            "finest_cdm_count": int(fine_count), "coarser_cdm_count": int(coarse_count),
            "finest_cdm_mass_msun": float(fine_mass * mass_unit),
            "coarser_cdm_mass_msun": float(coarse_mass * mass_unit),
            "coarser_fraction_of_cdm_mass": float(coarse_mass / (fine_mass + coarse_mass)),
        })
    result = {
        "snapshot": str(snapshot.resolve()), "scale_factor": epoch, "center_box": center_box.tolist(),
        "unit_source": units.source, "physical_box_kpc": units.box_kpc, "mass_unit_msun": mass_unit,
        "r200c_physical_kpc": r200c_kpc, "finest_cdm_particle_mass_code": fine_mass_code,
        "finest_cdm_particle_mass_msun": fine_mass_code * mass_unit, "particle_rows": particle_count,
        "domain_cdm_count": int(cdm_count), "apertures": apertures,
        "nearest_coarser_cdm_distance_physical_kpc": (
            float(nearest_coarse_box * units.box_kpc) if np.isfinite(nearest_coarse_box) else None
        ),
        "finest_cdm_target_inside_r200c": CDM_TARGET,
        "finest_cdm_target_met_inside_r200c": apertures[0]["finest_cdm_count"] >= CDM_TARGET,
    }

    if science_radii.size:
        science = []
        for index, radius in enumerate(science_radii, start=3):
            n_fine, n_coarse, n_star = counts[index]
            m_fine, m_coarse, m_star = masses[index]
            cdm_mass = m_fine + m_coarse
            science.append({
                "radius_physical_kpc": float(radius),
                "finest_cdm_count": int(n_fine),
                "coarser_cdm_count": int(n_coarse),
                "coarser_fraction_of_cdm_mass": float(m_coarse / cdm_mass) if cdm_mass else None,
                "stellar_particle_count": int(n_star),
                "stellar_mass_msun": float(m_star * mass_unit),
                "stellar_mass_weighted_effective_count": (
                    float(m_star**2 / star_mass_squared[index]) if n_star else None
                ),
            })
        result["science_sphere_apertures"] = science
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--center-box", type=float, nargs=3, required=True, help="Halo centre in the snapshot frame")
    parser.add_argument("--r200c-kpc", type=float, required=True, help="Physical R200c from the halo catalogue")
    parser.add_argument("--aexp", type=float, required=True, help="Catalogue expansion factor")
    parser.add_argument("--finest-mass-code", type=float, required=True, help="Finest CDM particle mass from the ICs")
    parser.add_argument("--science-radius-kpc", type=float, nargs="+", default=[],
                        help="Also count fine/coarse CDM and stars in spheres at these physical radii")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = inventory(
        args.snapshot, args.center_box, args.r200c_kpc, args.aexp, args.finest_mass_code,
        science_radii_kpc=args.science_radius_kpc,
    )
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
