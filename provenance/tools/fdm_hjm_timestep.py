"""Measure a time refinement of the registered two-rank HJM–wave run."""

import argparse
import json
from pathlib import Path

import numpy as np

from fdm_amr_interface import fields, regions
from fdm_amr_seed_phase_control import parent_clock, snapshot
from fdm_hjm_force_convergence import clocks_and_flux, compare, rank_boundary
from fdm_timestep_convergence import poisson_force
from fdm_uniform_projection import projection


def measure(baseline, refined, uniform):
    ref = [projection(uniform, index, 8) for index in (1, 2)]
    h0, d0, mask, start = fields(snapshot(baseline, 1), "hjm_case", fine_level=8)
    hb, db, mb, sb = fields(snapshot(baseline, 2), "hjm_case", fine_level=8)
    hf, df, mf, sf = fields(snapshot(refined, 1), "hjm_case", fine_level=8)
    np.testing.assert_equal([start, sb, sf], [0, 13, 26])
    np.testing.assert_array_equal(mask, mb)
    np.testing.assert_array_equal(mask, mf)
    for a, b in ((h0, ref[0][0]), (hb, ref[1][0]), (hf, hb)):
        np.testing.assert_allclose(list(a.values()), list(b.values()), rtol=1e-11, atol=0)
    tb, tf = [parent_clock((run/"run.log").read_text().splitlines(), 7)
              for run in (baseline, refined)]
    np.testing.assert_allclose(tb[[0, -1], [0, 1]], tf[[0, -1], [0, 1]], rtol=1e-11, atol=0)
    np.testing.assert_allclose(tf.reshape(-1, 2, 3)[:, (0, 1), (0, 1)], tb[:, :2], atol=4e-5, rtol=0)
    if not 0.49 < tf[:, 2].max()/tb[:, 2].max() < 0.51:
        raise ValueError("The refined clock did not halve the largest interval")
    checks = clocks_and_flux(refined, 7, 2, tf)
    delta_mass = (df-d0).mean(axis=(1, 2, 3))
    np.testing.assert_allclose(delta_mass, 0, rtol=0, atol=1e-10)
    rims = regions(mask)
    rb, rf = [rank_boundary(snapshot(run, index), 7, 2)
              for run, index in ((baseline, 2), (refined, 1))]
    np.testing.assert_array_equal(rb, rf)
    rims["rank_boundary"] = rb
    rims["fine_interface_at_rank_boundary"] = rb & rims["fine_interface"]
    ru0, ru1 = [poisson_force(density.sum(axis=0), header) for header, density, _ in ref]
    init = poisson_force(d0.sum(axis=0), h0)
    coarse_dt = poisson_force(db.sum(axis=0), hb)
    fine_dt = poisson_force(df.sum(axis=0), hf)
    delta_ref = ru1-ru0
    result = {}
    for name, final in (("baseline", coarse_dt), ("half_step", fine_dt)):
        result[name] = {"final": compare(final, ru1, rims, ru1),
                        "change": compare(final-init, delta_ref, rims, ru1)}
    result["half_step_minus_baseline"] = compare(fine_dt, coarse_dt, rims, ru1)
    contrib = {}
    for key, selection in rims.items():
        delta = (fine_dt-coarse_dt)[:, selection]
        error = (coarse_dt-init-delta_ref)[:, selection]
        contrib[key] = float(np.sum(delta*error)/np.sum(error**2))
    return dict(force=result, baseline_intervals=tb[:, 2].tolist(), refined_intervals=tf[:, 2].tolist(),
                correction_projection_on_baseline_error=contrib,
                mass_change=delta_mass.tolist(), diagnostics=checks)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "refined", "uniform"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    print(json.dumps(measure(args.baseline, args.refined, args.uniform), indent=2, allow_nan=False))
