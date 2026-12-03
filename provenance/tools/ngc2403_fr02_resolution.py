"""Compare NGC 2403 forces at three cell widths in the same 64 kpc periodic box."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from ngc2403_fr02_periodic_boxes import KPC_CM, solve_disc


MESHES = (256, 512, 1024)
BOX_KPC = 64


def run(inputs, output, workers):
    contract = json.loads((inputs / "source_contract.json").read_text())
    units = json.loads((inputs / "units.json").read_text())["newtonian_fields"][0]
    if not np.isclose(contract["unit_length_cm"] / KPC_CM, BOX_KPC) or units["nmesh"] != 512:
        raise ValueError("Unexpected 64 kpc reference grid or units")
    stars = np.loadtxt(inputs / "star_profile_code.dat", skiprows=1)
    gas = np.loadtxt(inputs / "hi_profile_code.dat", skiprows=1)
    compiled = np.genfromtxt(inputs / "compiled.csv", delimiter=",", names=True)
    halo = np.genfromtxt(inputs / "photometric.csv", delimiter=",", names=True)
    radii = compiled["radius_kpc"]
    if len(radii) != 64 or not np.all(np.diff(radii) > 0):
        raise ValueError("Expected the 64 matched radii")
    model_fields = {}
    grids = []
    for ml, suffix in ((.5, "05"), (.7, "07")):
        reference = halo[halo["stellar_ml"] == ml]
        errors = reference["sigma_vobs"]
        np.testing.assert_array_equal(radii, reference["radius_kpc"])
        np.testing.assert_array_equal(compiled["vobs"], reference["vobs"])
        np.testing.assert_array_equal(compiled["vobs_err"], errors)
        halo_v2 = reference["vnfw"]**2 - reference["vbar"]**2
        if not np.all(np.isfinite(halo_v2) & (halo_v2 > 0) & (errors > 0)):
            raise ValueError("Invalid photometric halo or velocity uncertainties")
        model_fields[ml] = {}
        for mesh in MESHES:
            masses, baryons, qumond = solve_disc(stars, gas, contract, ml, mesh // 2, radii,
                                                 units["unit_time_s"], workers, dx=1. / mesh)
            if mesh == 512:
                for label, predicted in (("newton", baryons), ("qumond", qumond)):
                    np.testing.assert_allclose(predicted, compiled[label + "_ml" + suffix], atol=1e-5, rtol=0.)
            model_fields[ml][mesh] = (qumond, np.sqrt(baryons**2 + halo_v2))
            grids.append(dict(stellar_ml=ml, uniform_mesh=mesh, cell_width_kpc=BOX_KPC/mesh,
                              stellar_mass_msun=masses[0], gas_mass_msun=masses[1]))
            print(json.dumps(grids[-1]), flush=True)
    with (output / "resolution_rings.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("stellar_ml", "radius_kpc", "observed_km_s", "sigma_observed_km_s",
                         "qumond_256", "qumond_512", "qumond_1024", "photometric_nfw_256",
                         "photometric_nfw_512", "photometric_nfw_1024", "qumond_fine_change_km_s",
                         "nfw_fine_change_km_s", "signed_fine_model_gap_km_s", "signed_model_gap_change_km_s", "qumond_fine_change_over_sigma",
                         "nfw_fine_change_over_sigma"))
        for ml, fields in model_fields.items():
            q_coarse, n_coarse = fields[256]
            q_reference, n_reference = fields[512]
            q_fine, n_fine = fields[1024]
            sigma = compiled["vobs_err"]
            q_change, n_change = q_fine - q_reference, n_fine - n_reference
            writer.writerows(zip(np.full(len(radii), ml), radii, compiled["vobs"], sigma, q_coarse,
                                 q_reference, q_fine, n_coarse, n_reference, n_fine, q_change, n_change,
                                 q_fine - n_fine, q_change - n_change, abs(q_change)/sigma, abs(n_change)/sigma))
    with (output / "resolution_grids.json").open("x") as stream:
        json.dump(dict(box_kpc=BOX_KPC, surface_density_quadrature="cell centres", grids=grids),
                  stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.inputs, args.output, args.workers)
