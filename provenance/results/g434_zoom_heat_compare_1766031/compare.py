"""Compare the four completed arms of a Group 434 cooling-epoch restart."""
import argparse
import json
import math
from pathlib import Path


def load(path, marker):
    if (path / "COMPLETE").read_text().strip() != "G434_ZOOM_COOLING_EPOCH_VERIFIED":
        raise ValueError(f"Incomplete cooling-epoch restart: {path}")
    if f"method: {marker}," not in (path / "output_policy.txt").read_text():
        raise ValueError(f"Unexpected cooling mode in {path}")
    summary = json.loads((path / "summary.json").read_text())
    thermal = json.loads((path / "thermal.json").read_text())
    return dict(
        name=path.name,
        timing=summary["timesteps"],
        initial_a=summary["initial_scale_factor"],
        final_a=summary["final_scale_factor"],
        initial_t=summary["initial_time"],
        final_t=summary["final_time"],
        initial_leaves=summary["leaves"],
        final_leaves=summary["final_leaves"],
        gas_mass=summary["gas_mass"],
        stars=summary["stars"],
        sinks=summary["sinks"],
        final_force_rms=summary["rms_force"][-1],
        final_energy=summary["final_gas_energy"],
        cooling_change=thermal["cooling"],
        regrids=summary["regrids"],
    )


def difference(first, second):
    """Return first minus second at the common physical epoch."""
    return dict(
        log_total_energy=math.log(first["final_energy"] / second["final_energy"]),
        total_energy=first["final_energy"] - second["final_energy"],
        radiative_energy=first["cooling_change"] - second["cooling_change"],
        relative_force_rms=first["final_force_rms"] / second["final_force_rms"] - 1.,
        final_leaves=first["final_leaves"] - second["final_leaves"],
    )


def compare(paths):
    endpoint_coarse, endpoint_fine, midpoint_coarse, midpoint_fine = (
        load(path, marker) for path, marker in zip(paths, ("endpoint", "endpoint", "both", "both"))
    )
    arms = (endpoint_coarse, endpoint_fine, midpoint_coarse, midpoint_fine)
    for row, expected in zip(arms, ([.17], [.085, .085], [.17], [.085, .085])):
        if len(row["timing"]) != len(expected) or any(
            abs(actual - target) > 1e-12 for actual, target in zip(row["timing"], expected)
        ):
            raise ValueError(f"Unexpected timing for {row['name']}")
        for key, atol in (("initial_a", 1e-12), ("final_a", 1e-12),
                          ("initial_t", 1e-11), ("final_t", 1e-11), ("gas_mass", 1e-11)):
            if not math.isclose(row[key], arms[0][key], rel_tol=0., abs_tol=atol):
                raise ValueError(f"Unmatched {key} for {row['name']}")
        for key in ("initial_leaves", "stars", "sinks"):
            if row[key] != arms[0][key]:
                raise ValueError(f"Unmatched {key} for {row['name']}")
    endpoint = difference(endpoint_coarse, endpoint_fine)
    midpoint = difference(midpoint_coarse, midpoint_fine)
    endpoint_size = abs(endpoint["log_total_energy"])
    return dict(
        arms=arms,
        endpoint_timestep_difference=endpoint,
        midpoint_timestep_difference=midpoint,
        midpoint_minus_endpoint_coarse=difference(midpoint_coarse, endpoint_coarse),
        midpoint_minus_endpoint_fine=difference(midpoint_fine, endpoint_fine),
        midpoint_to_endpoint_error=abs(midpoint["log_total_energy"]) / endpoint_size if endpoint_size else None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs=4,
                        help="Endpoint coarse, endpoint fine, midpoint coarse and midpoint fine run directories")
    args = parser.parse_args()
    print(json.dumps(compare(args.runs), indent=2, allow_nan=False))
