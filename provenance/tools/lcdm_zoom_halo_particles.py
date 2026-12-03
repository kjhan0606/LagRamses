"""Count CDM mass classes within a catalogued halo in one lagRamses HDF5 snapshot."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from ramses_snapshot_units import physical_units

CHUNK_SIZE = 500_000
PTYPE_DM = 0  # Native cuRamses/lagRamses ptypep, not the RAMSES FAM_DM field.
CDM_TARGET = 1_000_000


def inventory(snapshot, center_box, r200c_kpc, expected_a, fine_mass_code):
    center_box = np.asarray(center_box, dtype=np.float64)
    if center_box.shape != (3,) or not np.all((0 <= center_box) & (center_box < 1)):
        raise ValueError("Expected three halo-centre coordinates in [0, 1) in the snapshot frame")
    inputs = np.array([r200c_kpc, expected_a, fine_mass_code])
    if not np.all(np.isfinite(inputs) & (inputs > 0)):
        raise ValueError("Radius, scale factor and finest CDM mass must be finite and positive")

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
        radius_box = radius_kpc / units.box_kpc
        if radius_box[-1] >= 0.5:
            raise ValueError("The 3R200c aperture must fit within half the physical box width")
        mass_unit = units.mass_msun

        particles = handle["particles"]
        particle_count = len(particles["mass"])
        fields = [particles[name] for name in ("mass", "ptypep", "x_1", "x_2", "x_3")]
        if any(field.shape != (particle_count,) for field in fields) or particles["ptypep"].dtype.kind not in "iu":
            raise ValueError("Unexpected native particle datasets")
        counts = np.zeros((3, 2), dtype=np.int64)
        masses = np.zeros((3, 2))
        cdm_count = 0
        nearest_coarse_box = np.inf
        for start in range(0, particle_count, CHUNK_SIZE):
            block = slice(start, min(start + CHUNK_SIZE, particle_count))
            cdm = particles["ptypep"][block] == PTYPE_DM
            if not cdm.any():
                continue
            cdm_count += np.count_nonzero(cdm)
            mass = np.asarray(particles["mass"][block][cdm], dtype=np.float64)
            fine = np.isclose(mass, fine_mass_code, rtol=1e-5, atol=0)
            xyz = np.column_stack([particles[f"x_{axis}"][block][cdm] for axis in (1, 2, 3)])
            if (not np.all(np.isfinite(mass) & (fine | (mass > fine_mass_code)))
                    or not np.all((0 <= xyz) & (xyz <= 1))):
                raise ValueError("Invalid CDM mass class or periodic position")
            delta = (xyz - center_box + 0.5) % 1 - 0.5
            distance = np.linalg.norm(delta, axis=1)
            nearest_coarse_box = min(nearest_coarse_box, distance[~fine].min(initial=np.inf))
            for index, limit in enumerate(radius_box):
                inside = distance <= limit
                for mass_class, mask in enumerate((inside & fine, inside & ~fine)):
                    counts[index, mass_class] += np.count_nonzero(mask)
                    masses[index, mass_class] += mass[mask].sum()

    if counts[0].sum() == 0:
        raise ValueError("The supplied R200c sphere contains no CDM particles")
    apertures = []
    for multiple, (radius, (fine_count, coarse_count), (fine_mass, coarse_mass)) in enumerate(
        zip(radius_kpc, counts, masses), start=1
    ):
        apertures.append({
            "r200c_multiple": multiple, "radius_physical_kpc": float(radius),
            "finest_cdm_count": int(fine_count), "coarser_cdm_count": int(coarse_count),
            "finest_cdm_mass_msun": float(fine_mass * mass_unit),
            "coarser_cdm_mass_msun": float(coarse_mass * mass_unit),
            "coarser_fraction_of_cdm_mass": float(coarse_mass / (fine_mass + coarse_mass)),
        })
    return {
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--center-box", type=float, nargs=3, required=True, help="Halo centre in the snapshot frame")
    parser.add_argument("--r200c-kpc", type=float, required=True, help="Physical R200c from the halo catalogue")
    parser.add_argument("--aexp", type=float, required=True, help="Catalogue expansion factor")
    parser.add_argument("--finest-mass-code", type=float, required=True, help="Finest CDM particle mass from the ICs")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = inventory(args.snapshot, args.center_box, args.r200c_kpc, args.aexp, args.finest_mass_code)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
