"""Locate the density sources of the measured HJM force-change residual."""

import argparse
import json
from pathlib import Path

import numpy as np

from fdm_amr_boundary_sources import decompose_force, density_localization
from fdm_amr_interface import fields, regions
from fdm_amr_seed_phase_control import snapshot
from fdm_composite_residual_sources import species_projections
from fdm_uniform_projection import projection


def measure(low, high, uniform, baseline):
    recorded = json.loads((baseline / "force.json").read_text())["cases"]
    ref = [projection(uniform, i, 8) for i in (1, 2)]
    evolved, checked = {}, {}
    for name, path, level in (("base64_rank2", low, 7), ("base128_rank2", high, 8)):
        samples = [fields(snapshot(path, i), "hjm_case", fine_level=level) for i in (1, 2)]
        for state, anchor in zip(samples, ref, strict=True):
            np.testing.assert_allclose(list(state[0].values()), list(anchor[0].values()), rtol=1e-11, atol=0)
            np.testing.assert_equal(state[3], anchor[2])
        h0, d0, m0, _ = samples[0]
        h1, d1, m1, _ = samples[1]
        np.testing.assert_array_equal(m0, m1)
        if name == "base64_rank2":
            mask = m0
        else:
            np.testing.assert_array_equal(mask, m0)
        evolved[name] = (d1-ref[1][1])-(d0-ref[0][1])*h0["aexp"]/h1["aexp"]
        checked[name] = recorded[name]["change"]
    evolved["high_minus_low"] = evolved["base128_rank2"]-evolved["base64_rank2"]
    masks = regions(mask)
    result = {}
    for name, components in evolved.items():
        force = decompose_force(components.sum(axis=0), h1, masks)
        species = species_projections(components, h1, masks)
        for region, row in force.items():
            np.testing.assert_allclose(sum(species[region].values()), 1, rtol=1e-11, atol=0)
            row["species_projection_fraction"] = species[region]
            if name in checked:
                np.testing.assert_allclose(row["force_rms_code"], checked[name][region]["delta_rms_code"],
                                           rtol=1e-8, atol=1e-26)
            row["force_rms_over_uniform_final"] = (
                row["force_rms_code"]/checked["base128_rank2"][region]["reference_rms_code"])
        result[name] = dict(force=force, density_profiles={
            species: density_localization(component, mask)
            for species, component in zip(("gas", "wave"), components, strict=True)})
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("low", "high", "uniform", "baseline"):
        cli.add_argument(key, type=Path)
    args = cli.parse_args()
    print(json.dumps(measure(args.low, args.high, args.uniform, args.baseline), indent=2, allow_nan=False))
