"""Compare AMR transfers against a matched uniform-grid wave reference."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_fdm_clock import audit
from fdm_amr_interface import compare_regions, fields, lowpass_force, regions
from fdm_timestep_convergence import poisson_force


def compare(root, endpoint):
    control = json.loads((root / "controls.json").read_text())
    expected = control["histories"]["wave64"]["parent_intervals"]
    if not control["common_parent_steps"]:
        raise ValueError("The archived controls must have a matched clock")
    cases = {"uniform": 7, "native_wave": 7, "uniform_wave": 7, "wave128": 8, "hjm_wave": 7}
    start_force, end_force, histories = {}, {}, {}
    initial_header = final_header = refined = None
    for name, fine_level in cases.items():
        run = root / name
        initial, d0, m0, start = fields(run / "output_00001/data_00001.h5", name, fine_level=fine_level)
        final, d1, m1, steps = fields(run / "output_00002/data_00002.h5", name, fine_level=fine_level)
        if start != 0 or steps != len(expected):
            raise ValueError(f"{name} has incorrect recorded steps")
        np.testing.assert_allclose([initial["aexp"], final["aexp"]],
                                   [float(np.float32(.01)), endpoint], rtol=1.e-11, atol=0)
        if initial_header is None:
            initial_header, final_header = initial, final
        np.testing.assert_allclose(list(initial.values()), list(initial_header.values()), rtol=1.e-11, atol=0)
        np.testing.assert_allclose(list(final.values()), list(final_header.values()), rtol=1.e-11, atol=0)
        if name != "uniform":
            if refined is None:
                refined = m0
            np.testing.assert_array_equal(m0, refined)
            np.testing.assert_array_equal(m1, refined)

        lines = (run / "run.log").read_text().splitlines()
        first = fine_level if name == "uniform" else fine_level-1
        clock = audit(lines, first, steps)
        levels = clock["levels"]
        if not clock["matched"] or set(levels) != set(range(first, fine_level+1)):
            raise ValueError(f"{name} clock hierarchy is incorrect")
        if levels[first]["representation"] != ("hjm" if name == "hjm_wave" else "wave"):
            raise ValueError(f"{name} used the wrong base representation")
        if levels[fine_level]["representation"] != "wave" or levels[fine_level]["calls"] != steps:
            raise ValueError(f"{name} did not take synchronous wave steps")
        clock_rows = [row.split("RAR_FDM_CLOCK_V1", 1)[1].split()
                      for row in lines if "RAR_FDM_CLOCK_V1" in row]
        dt = [float(row[9]) for row in clock_rows if int(row[1]) == first]
        np.testing.assert_allclose(dt, expected, rtol=1.e-10, atol=1.e-13)
        difference = d1.mean(axis=(1, 2, 3)) - d0.mean(axis=(1, 2, 3))
        np.testing.assert_allclose(difference, 0, atol=1.e-12, rtol=0)
        histories[name] = dict(steps=steps, total_mass_change=difference.tolist())
        start_force[name] = poisson_force(d0.sum(axis=0), initial)
        end_force[name] = poisson_force(d1.sum(axis=0), final)

    masks = regions(refined)
    results = {}
    for label, limit in (("full", None), ("modes_le_8", 8), ("modes_le_16", 16)):
        init, end = start_force, end_force
        if limit is not None:
            init = {name: lowpass_force(vector, limit) for name, vector in start_force.items()}
            end = {name: lowpass_force(vector, limit) for name, vector in end_force.items()}
        change = {name: end[name]-init[name] for name in cases}
        ref = "uniform"
        results[label] = {
            name: dict(initial_force=compare_regions(init[name], init[ref], masks),
                       end_force=compare_regions(end[name], end[ref], masks),
                       force_change=compare_regions(change[name], change[ref], masks),
                       force_change_over_final=compare_regions(change[name], change[ref], masks,
                                                               normalization=end[ref]))
            for name in cases if name != ref
        }
    return dict(endpoint=endpoint, common_parent_steps=True, histories=histories, comparisons=results)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("endpoint", type=float)
    args = cli.parse_args()
    print(json.dumps(compare(args.root, args.endpoint), indent=2, allow_nan=False))
