"""Verify the coupled composite wave solver under spatial refinement."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_fdm_clock import audit
from fdm_amr_composite_native import check_composite_records
from fdm_amr_interface import compare_regions, fields, lowpass_force, regions
from fdm_timestep_convergence import poisson_force


def sample(root, number, case, level):
    return fields(root / f"output_{number:05d}/data_{number:05d}.h5", case, fine_level=level)


def measure(root, spatial, uniform, clocks, endpoint):
    expected = json.loads(clocks.read_text())["histories"]["wave64"]["parent_intervals"]
    reference = uniform / "uniform"
    u0, ud0, _, us0 = sample(reference, 1, "uniform", 7)
    u1, ud1, _, us1 = sample(reference, 2, "uniform", 7)
    if us0 != 0 or us1 != len(expected):
        raise ValueError("Wrong uniform reference extent")
    reference_final = poisson_force(ud1.sum(axis=0), u1)
    reference_change = reference_final - poisson_force(ud0.sum(axis=0), u0)
    final, change, diagnostic, masses = {}, {}, {}, {}
    mask = None
    for n, level in ((32, 6), (64, 7), (128, 8)):
        name = f"mesh{n}"
        current = root / name
        h0, d0, m0, s0 = sample(current, 1, name, level)
        h1, d1, m1, steps = sample(current, 2, name, level)
        if s0 != 0 or steps != len(expected):
            raise ValueError(f"{name} incorrect start or end step")
        np.testing.assert_allclose(h1["aexp"], endpoint, atol=0, rtol=1.e-11)
        np.testing.assert_allclose(list(h0.values()), list(u0.values()), atol=0, rtol=1.e-11)
        np.testing.assert_allclose(list(h1.values()), list(u1.values()), atol=0, rtol=1.e-11)
        if mask is None:
            mask = m0
        np.testing.assert_array_equal(m0, mask)
        np.testing.assert_array_equal(m1, mask)
        old_initial = spatial / ("mesh64_initial" if n == 64 else name)
        old_header, old_density, old_mask, old_step = sample(old_initial, 1, "hjm_old", level)
        if old_step != 0:
            raise ValueError("The archived density is not initial")
        np.testing.assert_array_equal(old_mask, mask)
        np.testing.assert_allclose(list(old_header.values()), list(h0.values()), atol=0, rtol=1.e-11)
        np.testing.assert_allclose(d0, old_density, atol=3.e-12, rtol=0)

        lines = (current / "run.log").read_text().splitlines()
        recorded = audit(lines, level-1, steps)
        levels = recorded["levels"]
        if (not recorded["matched"] or set(levels) != {level-1, level}
                or any(row["representation"] != "wave" or row["calls"] != steps for row in levels.values())):
            raise ValueError(f"{name} did not retain the common gas and wave interval")
        rows = [row.split("RAR_FDM_CLOCK_V1", 1)[1].split() for row in lines if "RAR_FDM_CLOCK_V1" in row]
        np.testing.assert_allclose([float(row[9]) for row in rows if int(row[1]) == level-1], expected,
                                   atol=1.e-13, rtol=1.e-10)
        total_mass_change = d1.mean(axis=(1, 2, 3))-d0.mean(axis=(1, 2, 3))
        patch_mass_change = (d1-d0)[:, mask].sum(axis=1)/mask.size
        np.testing.assert_allclose(total_mass_change, 0, atol=1.e-10, rtol=0)
        masses[name] = dict(total=total_mass_change.tolist(), fine=patch_mass_change.tolist())
        diagnostic[name] = check_composite_records(lines, expected, n, patch_mass_change[1])
        final[name] = poisson_force(d1.sum(axis=0), h1)
        change[name] = final[name]-poisson_force(d0.sum(axis=0), h0)
    masks = regions(mask)
    comparisons = {}
    for label, cutoff in (("full", None), ("modes_le_8", 8), ("modes_le_16", 16)):
        g = dict(final, uniform=reference_final)
        dg = dict(change, uniform=reference_change)
        if cutoff is not None:
            g = {name: lowpass_force(vector, cutoff) for name, vector in g.items()}
            dg = {name: lowpass_force(vector, cutoff) for name, vector in dg.items()}
        pairs = [(name, "uniform") for name in final] + [("mesh32", "mesh64"), ("mesh64", "mesh128")]
        comparisons[label] = {
            f"{lhs}_minus_{rhs}": dict(
                final=compare_regions(g[lhs], g[rhs], masks, normalization=g["uniform"]),
                force_change=compare_regions(dg[lhs], dg[rhs], masks, normalization=g["uniform"]),
            )
            for lhs, rhs in pairs
        }
    return dict(endpoint=endpoint, parent_steps=len(expected), common_parent_steps=True,
                masses=masses, diagnostics=diagnostic, comparisons=comparisons)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("spatial", type=Path)
    cli.add_argument("uniform", type=Path)
    cli.add_argument("clocks", type=Path)
    cli.add_argument("endpoint", type=float)
    args = cli.parse_args()
    print(json.dumps(measure(args.root, args.spatial, args.uniform, args.clocks, args.endpoint),
                     indent=2, allow_nan=False))
