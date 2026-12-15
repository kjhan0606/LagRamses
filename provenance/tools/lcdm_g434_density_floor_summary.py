#!/usr/bin/env python3
"""Summarize initial gas density floors for the unit-box Group 434 readers."""

import argparse
import json
import math
from pathlib import Path
import re


LEVELS = tuple(range(8, 13))
BASE = "[RAR_IC_DENSITY]"
DETAIL = "[RAR_IC_DENSITY_DETAIL]"
THERMAL = "[RAR_COOLING_LEVEL]"
RHO_CRIT_H2 = 1.88e-29
# The Group 434 builds compile patch/cuRamses/units.f90.
MPC_CM = 3.08e24
MSUN_G = 1.98847e33


def unique_logged_value(pattern, log):
    matches = re.findall(pattern, log, re.M)
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one initial cosmology entry matching {pattern}")
    value = float(matches[0])
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"Invalid initial cosmology value: {value}")
    return value


def parse_record(text, integer_fields, real_fields):
    fields = dict(re.findall(r"(\w+)=\s*(\S+)", text))
    values = {name: int(fields[name]) for name in integer_fields}
    values.update({name: float(fields[name]) for name in real_fields})
    if any(values[name] < 0 for name in integer_fields) or any(
            not math.isfinite(values[name]) for name in real_fields):
        raise ValueError("Invalid density diagnostic record")
    return values


def summarize(log, allow_legacy=False, expected_redshift=None, levels=LEVELS):
    aexp = unique_logged_value(r"^\s*aexp=\s*(\S+) H0=\s*\S+ km s-1 Mpc-1$", log)
    if expected_redshift is not None and not math.isclose(aexp, 1/(1+expected_redshift), rel_tol=5e-4):
        raise ValueError(f"RAMSES started at a={aexp:g}, expected z={expected_redshift}")
    h = unique_logged_value(r"^\s*aexp=\s*\S+ H0=\s*(\S+) km s-1 Mpc-1$", log) / 100
    omega_m = unique_logged_value(r"^\s*omega_m=\s*(\S+) omega_l=", log)
    box = unique_logged_value(r"^\s*box size=\s*(\S+) h-1 Mpc\s*$", log)
    # units.f90 uses aexp^(-3) for the density unit and aexp^3 for
    # the volume of a unit comoving box, so the factors cancel.
    mass_unit = omega_m * RHO_CRIT_H2 * (box * MPC_CM)**3 / h / MSUN_G

    history = {level: [] for level in levels}
    pending = None
    for line in log.splitlines():
        line = line.lstrip()
        if line.startswith(BASE):
            if pending is not None and not allow_legacy:
                raise ValueError("Missing detail for a density initialization pass")
            row = parse_record(line, ("level", "active_floored", "leaf_floored"), ("dfact", "minimum", "floor"))
            level = row["level"]
            if level not in history or row["leaf_floored"] > row["active_floored"] or row["floor"] <= 0:
                raise ValueError(f"Invalid density floor counts at level {level}")
            history[level].append(row)
            pending = row
        elif line.startswith(DETAIL):
            extra = parse_record(
                line, ("level", "active_nonpositive", "leaf_nonpositive", "active_nonfinite", "leaf_nonfinite"),
                ("active_added_mass_code", "leaf_added_mass_code"),
            )
            if pending is None or pending["level"] != extra.pop("level"):
                raise ValueError("Density detail is missing its matching initialization record")
            for scope in ("active", "leaf"):
                if not 0 <= extra[f"{scope}_nonpositive"] <= pending[f"{scope}_floored"]:
                    raise ValueError(f"Inconsistent {scope} nonpositive count")
                mass = extra[f"{scope}_added_mass_code"]
                bound = pending[f"{scope}_floored"] * max(0., pending["floor"] - pending["minimum"]) * 2**(-3*pending["level"])
                # The old record prints the floor and minimum to nine significant digits.
                if mass < 0 or mass > bound * (1 + 1e-7) + 1e-16:
                    raise ValueError(f"Inconsistent {scope} added mass")
            if (extra["leaf_nonpositive"] > extra["active_nonpositive"]
                    or extra["leaf_nonfinite"] > extra["active_nonfinite"]
                    or extra["leaf_added_mass_code"] > extra["active_added_mass_code"]):
                raise ValueError("Inconsistent leaf and active density records")
            pending.update(extra)
            pending = None
    if pending is not None and not allow_legacy:
        raise ValueError("Missing detail for the last density initialization pass")
    if any(not passes for passes in history.values()):
        raise ValueError("Missing one or more expected refinement levels")
    rows = [history[level][-1].copy() for level in levels]
    detail_count = sum("leaf_added_mass_code" in row for passes in history.values() for row in passes)
    if detail_count not in (0, sum(len(passes) for passes in history.values())):
        raise ValueError("Mixed legacy and detailed density outputs")
    detailed = bool(detail_count)
    nonfinite = sum(row.get("active_nonfinite", 0) for passes in history.values() for row in passes)
    for row in rows:
        level = row["level"]
        row["initialization_passes_on_level"] = len(history[level])
        row["leaf_added_mass_bound_msun"] = (
            row["leaf_floored"] * max(0., row["floor"] - row["minimum"]) * 2**(-3*level) * mass_unit
        )
        if detailed:
            row["leaf_added_mass_msun"] = row["leaf_added_mass_code"] * mass_unit
            row["leaf_positive_below_floor"] = row["leaf_floored"] - row["leaf_nonpositive"]
    return {
        "scope": "Final initialization pass per level, unit code box, before evolution.",
        "status": "nonfinite_initial_density" if nonfinite else ("detailed" if detailed else "legacy_bounds_only"),
        "active_nonfinite_detections_over_all_passes": nonfinite if detailed else None,
        "mass_unit_msun": mass_unit,
        "cosmology": {"h": h, "omega_m": omega_m, "box_h_inv_Mpc": box, "initial_aexp": aexp},
        "levels": rows,
        "total_leaf_added_mass_bound_msun": sum(row["leaf_added_mass_bound_msun"] for row in rows),
        "total_leaf_added_mass_msun": sum(row["leaf_added_mass_msun"] for row in rows) if detailed else None,
    }


def thermal_budget(log, *, levels=LEVELS):
    calls = []
    for line in log.splitlines():
        if not line.lstrip().startswith(THERMAL):
            continue
        row = parse_record(line, ("level", "step", "leaf_updates", "heating_rhs_cells",
                                 "cooling_rhs_cells", "nonfinite_cells"),
                           ("aexp", "time_code", "heating_rhs_code", "cooling_rhs_code",
                            "committed_energy_code", "energy_unit_erg"))
        if (row["level"] not in levels or row["aexp"] <= 0 or row["energy_unit_erg"] <= 0
                or min(row["heating_rhs_code"], row["cooling_rhs_code"]) < 0
                or row["heating_rhs_cells"] + row["cooling_rhs_cells"] + row["nonfinite_cells"] > row["leaf_updates"]):
            raise ValueError("Inconsistent cooling level summary")
        calls.append(row)
    if not calls:
        return None
    if not any(row["leaf_updates"] for row in calls):
        raise ValueError("Cooling level summary contains no leaf updates")
    return {
        "calls": calls,
        "leaf_updates": sum(row["leaf_updates"] for row in calls),
        "nonfinite_updates": sum(row["nonfinite_cells"] for row in calls),
        "heating_rhs_erg": math.fsum(row["heating_rhs_code"] * row["energy_unit_erg"] for row in calls),
        "cooling_rhs_erg": math.fsum(row["cooling_rhs_code"] * row["energy_unit_erg"] for row in calls),
        "committed_energy_erg": math.fsum(row["committed_energy_code"] * row["energy_unit_erg"] for row in calls),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--allow-legacy", action="store_true", help="Allow upper bounds from a log without detailed counts")
    parser.add_argument("--expected-redshift", type=int, choices=(49, 99),
                        help="Check the starting scale factor reported by RAMSES")
    parser.add_argument("--expect-thermal", action="store_true", help="Verify thermal initialization and one cooling step")
    parser.add_argument("--require-thermal-budget", action="store_true",
                        help="Verify thermal initialization and require the AMR energy summary")
    args = parser.parse_args()
    log = args.log.read_text()
    report = summarize(log, args.allow_legacy, args.expected_redshift)
    if args.expect_thermal or args.require_thermal_budget:
        table_updates = log.count("Computing new cooling table")
        if "Computing cooling model" not in log or table_updates == 0:
            raise ValueError("Missing cosmological cooling initialization or coarse-step update")
        report["thermal"] = {
            "initial_T_over_mu_K": unique_logged_value(r"^\s*Starting with T/mu \(K\)\s*=\s*(\S+)", log),
            "coarse_table_updates": table_updates,
        }
        budget = thermal_budget(log)
        if budget is None and args.require_thermal_budget:
            raise ValueError("Missing AMR cooling energy summary")
        if budget is not None:
            report["thermal"]["budget"] = budget
            if budget["nonfinite_updates"] and report["status"] != "nonfinite_initial_density":
                report["status"] = "nonfinite_thermal_update"
    with args.output.open("x") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    if report["status"] == "nonfinite_initial_density":
        raise SystemExit("Detected nonfinite pre-floor gas densities")
    if report["status"] == "nonfinite_thermal_update":
        raise SystemExit("Detected nonfinite thermal energy updates")


if __name__ == "__main__":
    main()
