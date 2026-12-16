"""Test whether the HJM–wave density discrepancy follows a translated AMR patch."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import distance_transform_edt

from check_fdm_clock import audit
from fdm_amr_boundary_sources import density_difference, squared_norm
from fdm_amr_interface import N
from fdm_timestep_convergence import poisson_force


def band(mask, width):
    inside = distance_transform_edt(mask)
    outside = distance_transform_edt(~mask)
    return np.where(mask, inside, outside) <= width


def measure(original, shifted, endpoint, shift):
    controls = json.loads((original / "controls.json").read_text())
    if not controls["common_parent_steps"] or controls["endpoint"] != endpoint:
        raise ValueError("Unverified original control")
    histories = controls["histories"]
    clock = histories["wave64"]
    for name in ("wave_shift64", "hjm_shift64"):
        lines = (shifted / name / "run.log").read_text().splitlines()
        result = audit(lines, 6, clock["parent_steps"])
        state = result["levels"]
        expected = "hjm" if name.startswith("hjm_") else "wave"
        if (not result["matched"] or set(state) != {6, 7} or state[6]["representation"] != expected
                or state[7]["representation"] != "wave" or state[7]["calls"] != clock["parent_steps"]):
            raise ValueError(f"{name} changed the synchronous integration path")
        rows = [line.split("RAR_FDM_CLOCK_V1", 1)[1].split()
                for line in lines if "RAR_FDM_CLOCK_V1" in line]
        accepted = [float(r[9]) for r in rows if int(r[1]) == 6]
        np.testing.assert_allclose(accepted, clock["parent_intervals"], rtol=1.e-10, atol=1.e-13)

    pairs = [(original, "hjm_sync64", "wave64"), (shifted, "hjm_shift64", "wave_shift64")]
    datasets = []
    for root, hybrid, wave in pairs:
        (header0, d0), (header1, d1), mask = density_difference(root, hybrid, wave, 7, clock, endpoint)
        evolved = d1 - (header0["aexp"]/header1["aexp"])*d0
        force = poisson_force(evolved.sum(axis=0), header1)
        datasets.append((mask, evolved[1], force))
    old_mask, old, old_force = datasets[0]
    new_mask, new, new_force = datasets[1]
    np.testing.assert_array_equal(np.roll(old_mask, shift, axis=0), new_mask)
    profiles = {}
    for width in (2, 4):
        old_band, new_band = band(old_mask, width), band(new_mask, width)
        if (old_band & new_band).any():
            raise ValueError("The registered boundary bands overlap")
        np.testing.assert_equal(old_band.sum(), new_band.sum())
        profiles[str(width)] = dict(
            volume_fraction=float(old_band.mean()),
            original=dict(original_band=squared_norm(old[old_band])/squared_norm(old),
                          shifted_band=squared_norm(old[new_band])/squared_norm(old)),
            shifted=dict(original_band=squared_norm(new[old_band])/squared_norm(new),
                         shifted_band=squared_norm(new[new_band])/squared_norm(new)),
        )
    return dict(endpoint=endpoint, parent_steps=clock["parent_steps"], report_mesh=N,
                shift_analysis_cells=shift, squared_evolved_fdm_density=profiles,
                force_difference_rms_code=dict(original=np.sqrt(squared_norm(old_force)/N**3),
                                               shifted=np.sqrt(squared_norm(new_force)/N**3)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("original", type=Path)
    cli.add_argument("shifted", type=Path)
    cli.add_argument("endpoint", type=float)
    cli.add_argument("shift_analysis_cells", type=int)
    args = cli.parse_args()
    print(json.dumps(measure(args.original, args.shifted, args.endpoint, args.shift_analysis_cells),
                     indent=2, allow_nan=False))
