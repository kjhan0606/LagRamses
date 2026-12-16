"""Validate transverse HJM ghost geometry and compare its force error."""

import argparse
import json
from pathlib import Path

import numpy as np

from fdm_amr_interface import fields, regions
from fdm_amr_seed_phase_control import parent_clock, snapshot
from fdm_hjm_force_convergence import clocks_and_flux, compare, rank_boundary
from fdm_timestep_convergence import poisson_force
from fdm_uniform_projection import projection


def check(run, steps):
    lines = (run/"run.log").read_text().splitlines()
    records = [tuple(map(int, row.split("RAR_FDM_TRANSVERSE_GHOST_V1", 1)[1].split()))
               for row in lines if "RAR_FDM_TRANSVERSE_GHOST_V1" in row]
    expected = [(step, 8, *([4096]*6)) for step in range(steps) for _ in range(4)]
    if records != expected:
        raise ValueError("Incorrect orientation or half-step count in the affine ghost audit")
    return dict(steps=steps, affine_faces_per_half_drift=list(records[0][2:]),
                flux=clocks_and_flux(run, 7, 2, parent_clock(lines, 7)))


def measure(baseline, corrected, uniform):
    result = check(corrected, 13)
    clocks = [parent_clock((run/"run.log").read_text().splitlines(), 7) for run in (baseline, corrected)]
    np.testing.assert_allclose(clocks[1], clocks[0], rtol=1e-10, atol=1e-13)
    i, b, c = [fields(snapshot(run, index), "hjm_case", fine_level=8)
               for run, index in ((baseline, 1), (baseline, 2), (corrected, 1))]
    ref = [projection(uniform, index, 8) for index in (1, 2)]
    for field, control in ((i, ref[0]), (b, ref[1]), (c, ref[1])):
        np.testing.assert_allclose(list(field[0].values()), list(control[0].values()), rtol=1e-11, atol=0)
        np.testing.assert_equal(field[3], control[2])
        np.testing.assert_array_equal(field[2], i[2])
    mask = regions(i[2])
    edge = rank_boundary(snapshot(baseline, 2), 7, 2)
    np.testing.assert_array_equal(edge, rank_boundary(snapshot(corrected, 1), 7, 2))
    mask["rank_boundary"] = edge
    mask["fine_interface_at_rank_boundary"] = edge & mask["fine_interface"]
    g0, old, new, ref0, ref1 = [poisson_force(frame[1].sum(axis=0), frame[0])
                                for frame in (i, b, c, *ref)]
    result["force"] = {}
    for name, field in (("baseline", old), ("transverse", new)):
        result["force"][name] = dict(final=compare(field, ref1, mask, ref1),
                                     change=compare(field-g0, ref1-ref0, mask, ref1))
    mass = (c[1]-i[1]).mean(axis=(1, 2, 3))
    np.testing.assert_allclose(mass, 0, atol=1e-10, rtol=0)
    result["mass_change"] = mass.tolist()
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("gate", "measure"))
    cli.add_argument("baseline", type=Path)
    cli.add_argument("run", type=Path)
    cli.add_argument("uniform", type=Path)
    args = cli.parse_args()
    result = check(args.run, 1) if args.mode == "gate" else measure(args.baseline, args.run, args.uniform)
    print(json.dumps(result, indent=2, allow_nan=False))
