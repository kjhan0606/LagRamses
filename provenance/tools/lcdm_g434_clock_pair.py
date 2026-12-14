"""Compare two completed Group 434 runs with the same solver and different cooling durations."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from lcdm_g434_metal_pair import cooling_mesh, difference
from lcdm_g434_thermal_pair import settings


COMMON = ("ramses_final3d", "effective.nml", "baseline.nml", "job.sbatch", "solver_revision.txt",
          "ic_source.txt", "selected_inputs.sha256", "solver_build_payload.sha256", "build_revisions.txt",
          "baseline_density.json", "lcdm_g434_density_floor_summary.py", "lcdm_g434_thermal_pair.py",
          "lcdm_g434_metal_pair.py")


def verified(root, manifest, names):
    expected = {}
    for line in (root/manifest).read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if name in expected:
            raise ValueError("Duplicate file in "+manifest)
        expected[name] = digest
    for name in names:
        with (root/name).open("rb") as stream:
            sha = hashlib.sha256()
            for block in iter(lambda: stream.read(1024*1024), b""):
                sha.update(block)
        if sha.hexdigest() != expected.get(name):
            raise ValueError("Unverified "+name)
    return {name: expected[name] for name in names}


def load(root, mode):
    if ((root/"FAILED").exists() or "RAMSES_dumps=0" not in (root/"COMPLETE").read_text().splitlines()
            or any(root.glob("output_[0-9]*")) or any(root.glob("backup_[0-9]*"))):
        raise ValueError("Expected successful reader without snapshots")
    verified(root, "artifacts.sha256", ("inputs.sha256", "thermal_pair.json", "density_floor_summary.json",
                                       "scalar_inventory.json", "reader_density_check.json", "run.log"))
    hashes = verified(root, "inputs.sha256", COMMON + ("clock_mode.txt",))
    hashes.pop("clock_mode.txt")
    settings((root/"baseline.nml").read_text(), (root/"effective.nml").read_text())
    def read(name):
        return json.loads((root/name).read_text())
    report = read("thermal_pair.json")
    clock = report["clock_audit"]["native_clock"]
    state = read("scalar_inventory.json")
    if ((root/"clock_mode.txt").read_text().strip() != mode or clock["mode"] != mode
            or report["metal_enabled"] or not report["matched_initial_density"]
            or not state["gas_mass_audit"]["within_initial_interval"]):
        raise ValueError("Invalid configuration or initial mass")
    return hashes, read("reader_density_check.json"), state, read("density_floor_summary.json")["thermal"], clock


def response(control, integrated, clock):
    for run in (control, integrated):
        cooling_mesh(run["budget"]["calls"])
    comparison = difference(control, integrated, sign="integrated minus endpoint")
    ratios = clock["duration_ratios"]
    if len(ratios) != len(comparison["calls"]) or not all(0 < r < 1 for r in ratios):
        raise ValueError("Invalid duration ratios")
    for old, row, ratio in zip(control["budget"]["calls"], comparison["calls"], ratios):
        row["duration_ratio"] = ratio
        unit = old["energy_unit_erg"]
        # Baseline average power times the change in duration, per call.
        # No assumption of linear heating or identical evolved states.
        for field in ("heating_rhs", "cooling_rhs", "committed_energy"):
            fixed = old[field+"_code"]*unit*(ratio-1)
            row[field+"_duration_erg"] = fixed
            row[field+"_remainder_erg"] = row[field+"_delta_erg"]-fixed
        row["stored_minus_source_delta_erg"] = row["committed_energy_delta_erg"]-row["net_source_delta_erg"]
    for level, result in [(None, comparison["all_levels"]), *comparison["levels"].items()]:
        rows = [r for r in comparison["calls"] if level is None or r["level"] == level]
        for key in rows[0]:
            if key.endswith(("_duration_erg", "_remainder_erg", "stored_minus_source_delta_erg")):
                result[key] = math.fsum(r[key] for r in rows)
        gross = math.fsum(abs(r["committed_energy_delta_erg"]) for r in rows)
        result["sum_abs_call_change_erg"] = gross
        result["signed_over_absolute_change"] = result["committed_energy_delta_erg"]/gross if gross else None
    return comparison


def compare(endpoint, integrated):
    a, b = load(endpoint, "endpoint"), load(integrated, "integrated")
    if a[:2] != b[:2]:
        raise ValueError("Different solver, ICs, analysis, settings or starting densities")
    def used_clocks(state):
        ticks = state["fine_steps"]
        if len(ticks) != 9 or any(len(tick) != 4 for tick in ticks):
            raise ValueError("Missing clock interval")
        return ticks[:-1], ticks[-1][:2], ticks[-1][3]
    if used_clocks(a[2]) != used_clocks(b[2]):
        raise ValueError("Different fine intervals")
    for key in ("initial_dm_by_rank", "initial_leaves", "cooling_leaves_by_level"):
        if a[2][key] != b[2][key]:
            raise ValueError("Unmatched "+key)
    return dict(endpoint=str(endpoint.resolve()), integrated=str(integrated.resolve()),
                common_sha256=a[0], clock=b[4], thermal=response(a[3], b[3], b[4]),
                base_energy=[run[2]["base_energy"] for run in (a,b)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("endpoint", type=Path)
    parser.add_argument("integrated", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.endpoint, args.integrated), indent=2, allow_nan=False))
