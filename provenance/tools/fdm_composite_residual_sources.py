"""Decompose the live AMR force discrepancy relative to a refined uniform wave control."""

import argparse
import json
from pathlib import Path

import numpy as np

from fdm_amr_boundary_sources import decompose_force, density_localization, squared_norm
from fdm_amr_interface import fields, regions
from fdm_timestep_convergence import poisson_force
from fdm_uniform_projection import projection


def species_projections(density, header, masks):
    gas, wave = (poisson_force(rho, header) for rho in density)
    combined = gas+wave
    return {
        region: {
            species: float(np.vdot(force[:, mask], combined[:, mask]).real)/squared_norm(combined[:, mask])
            for species, force in (("gas", gas), ("fdm", wave))
        }
        for region, mask in masks.items()
    }


def samples(path, reference, expected_steps):
    results = []
    for index, step in enumerate((0, expected_steps), 1):
        file = path / f"output_{index:05d}" / f"data_{index:05d}.h5"
        header, density, refined, actual = fields(file, "wave128", fine_level=8)
        ref_header, ref_density, ref_step = projection(reference, index, 8)
        if actual != step or ref_step != step:
            raise ValueError(f"Expected step {step} in {file}")
        for key in header:
            np.testing.assert_allclose(header[key], ref_header[key], rtol=1.e-11, atol=0)
        results.append((header, density-ref_density, refined))
    np.testing.assert_array_equal(results[0][2], results[1][2])
    return results


def compare(root, composite, native):
    original = json.loads((root / "resolution.json").read_text())
    reports = {}
    for label, run in (("composite128", composite), ("native128", native)):
        (h0, initial, refined), (h1, final, _) = samples(run, root / "mesh256", original["physical_steps"])
        masks = regions(refined)
        evolved = final - (h0["aexp"]/h1["aexp"])*initial
        expected = original["comparisons"]["full"][f"{label}_minus_uniform256"]
        report = {}
        for kind, density, header in (("final", final, h1), ("force_change", evolved, h1)):
            forces = decompose_force(density.sum(axis=0), header, masks)
            species = species_projections(density, header, masks)
            for region, row in forces.items():
                target = expected[kind][region]
                np.testing.assert_allclose(row["force_rms_code"], target["delta_rms_code"],
                                           rtol=1.e-8, atol=1.e-26)
                np.testing.assert_allclose(sum(species[region].values()), 1., rtol=1.e-11, atol=0)
                row["species_projection_fraction"] = species[region]
                row["force_rms_over_uniform_final"] = row["force_rms_code"]/target["reference_rms_code"]
            report[kind] = {
                "force": forces,
                "density_profiles": {
                    name: density_localization(component, refined)
                    for name, component in zip(("gas", "fdm"), density, strict=True)
                }
            }
        reports[label] = report
    return dict(endpoint=original["endpoint"], against="uniform256 on common 128 cubed mesh",
                projection="Signed inner product with total force discrepancy, divided by its squared norm",
                comparisons=reports)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("uniform_projection", "composite", "native"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.uniform_projection, args.composite, args.native),
                     indent=2, allow_nan=False))
