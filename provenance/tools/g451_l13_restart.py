"""Prepare the first same-layout continuation of the G451 L13 pair."""
import json
import math
from pathlib import Path
import re
import shutil
import sys

import h5py

from g451_l13_continue import GIB, L12, L13, MAX_HOURS, mpi_accounting
from g451_population import stellar_budget, transition
from g451_rank_epoch import replace
from g451_resources import read_accounting
from g451_writer import check as check_writer


L12_NEXT = {"l": "1802556", "q": "1802555"}


def read(path):
    return json.loads(path.read_text())


def matches(value, expected):
    return math.isclose(value, expected, rel_tol=1.e-11)


def setting(deck, key):
    values = re.findall(rf"(?m)^[ \t]*{key}[ \t]*=[ \t]*([^\n]+)$", deck)
    if len(values) != 1:
        raise ValueError(f"Expected exactly one {key} assignment")
    return values[0].strip()


def restart_deck(text, model, previous, target_a, step_limit):
    required = {
        "nrestart": "0", "nstepmax": "1024", "noutput": "1", "tout": "1.0d100",
        "foutput": "1000000000", "fbackup": "1000000000", "match_aout": ".true.",
        "levelmin": "8", "levelmax": "20", "rar_birth_level": "20",
        "cosmo": ".true.", "hydro": ".true.", "poisson": ".true.", "use_fftw": ".true.",
        "abort_on_mg_nonconvergence": ".true.", "cooling": ".true.", "metal": ".true.",
        "haardt_madau": ".true.", "sink": ".true.", "sink_AGN": ".true.",
        "agn": ".true.", "eps_star": "0.01",
        "rt": ".false.", "radiation_transport": "'none'", "dust_mass_enabled": ".false.",
        "use_mond": ".true." if model == "q" else ".false.",
        "outformat": "'hdf5'",
    }
    for key, expected in required.items():
        if setting(text, key) != expected:
            raise ValueError(f"L13 parent has an unexpected {key}")
    if re.findall(r"(?i)\bfeedback_mode\s*=\s*'([^']+)'", text) != ["channel_resolved"]:
        raise ValueError("Restart requires the configured stellar feedback channels")
    epoch = setting(text, "aout")
    if (not matches(float(epoch), previous["aexp"])
            or not .01 < previous["aexp"] < target_a < 1
            or not 0 < previous["step"] <= 1024 or not previous["step"] < step_limit):
        raise ValueError("Invalid L13 parent or target clock")
    if re.search(r"(?im)^[ \t]*informat[ \t]*=", text):
        raise ValueError("Fresh L13 parent already declares a restart format")
    for key, old, new in (("nrestart", 0, 1), ("nstepmax", 1024, step_limit),
                          ("aout", epoch, format(target_a, ".17g")),
                          ("outformat", "'hdf5'", "'hdf5'\n informat=\"hdf5\"")):
        text = replace(text, key, old, new)
    return text


def cost(previous, first, next_epoch, high, low_first, low_next, rank_gib):
    """Use the measured L12 interval ratio to forecast cost on the L13 layout."""
    reference_steps = next_epoch["step"] - first["step"]
    if reference_steps <= 0 or not matches(previous["aexp"], first["aexp"]):
        raise ValueError("Invalid measured reference interval")
    steps = math.ceil(previous["step"] * reference_steps / first["step"])
    seconds = high["elapsed_s"] * low_next["elapsed_s"] / low_first["elapsed_s"]
    hours = max(1, math.ceil(1.5 * seconds / 3600))
    update_limit = math.ceil(1.5 * steps)
    size = math.ceil(previous["checkpoint_bytes"] * max(
        1., next_epoch["checkpoint_bytes"] / first["checkpoint_bytes"]))
    return dict(estimated_steps=steps, estimated_hours=seconds / 3600,
                requested_hours=hours, nstepmax=previous["step"] + update_limit,
                estimated_dump_bytes=size, measured_l13=high,
                passes_time=hours <= MAX_HOURS and update_limit <= 1024,
                passes_memory=1.25 * high["peak_rank_gib"] <= rank_gib)


def check_snapshot(path, summary, model, ranks, deck):
    if path.is_symlink() or path.stat().st_size != summary["checkpoint_bytes"]:
        raise ValueError("Unexpected snapshot path or size")
    args = {"mass_cut_refine": float(setting(deck, "mass_cut_refine"))} if model == "l" else {}
    with h5py.File(path, "r") as handle:
        record = check_writer(handle, model, ranks, **args)
        header = handle["header"].attrs
        if (record["step"] != summary["step"] or header["aexp"].item() != summary["aexp"]
                or header["levelmin"].item() != 8 or header["nlevelmax"].item() != 20
                or handle["particles"].attrs["npart_total"].item() != summary["particles"]):
            raise ValueError("Checkpoint header disagrees with archived inventory")
    return record


def plan(base, stage, left, right, table, output):
    prepared = base / "initial_conditions" / f"g451_reader_inputs_{stage}"
    capacity = read(prepared / "capacity.json")
    if capacity["target"] != "g451" or capacity["initial_ic_levels"] != [8, 13]:
        raise ValueError("Expected verified G451 L13 inputs")
    model_plans, texts, transports = {}, {}, {}
    for model, job in (("l", left), ("q", right)):
        ranks, rank_gib = L13[model]
        _, first_id, low_ranks = L12[model]
        next_id = L12_NEXT[model]
        prev = base / "runs" / f"g451_l13_epoch_{model}_{job}"
        first = read(base / "runs" / f"g451_epoch_{model}_{first_id}" / "summary.json")
        next_epoch = read(base / "runs" / f"g451_resume_{model}_{next_id}" / "summary.json")
        previous = read(prev / "summary.json")
        if any(row["model"] != model for row in (first, next_epoch, previous)):
            raise ValueError("Mixed gravity branches")
        if read(prev / "capacity.json") != capacity:
            raise ValueError("L13 job used a different input layout")
        text = (prev / "effective.nml").read_text()
        transports[model] = [setting(text, key) for key in ("riemann", "slope_type")]
        record = check_snapshot(prev / "output_00001/data_00001.h5", previous, model, ranks, text)
        allocation = cost(previous, first, next_epoch, mpi_accounting(table, job, ranks),
                          mpi_accounting(table, first_id, low_ranks),
                          mpi_accounting(table, next_id, low_ranks), rank_gib)
        target = next_epoch["aexp"]
        texts[model] = restart_deck(text, model, previous, target, allocation["nstepmax"])
        cdm = capacity["initial_lcdm_hierarchy"]["cdm"] if model == "l" else 0
        model_plans[model] = dict(**allocation, parent_job=job, parent=str(prev), writer=record,
                                 expected_cdm=cdm, start_aexp=previous["aexp"],
                                 start_step=previous["step"], noutput=1, scheduled_aout=target,
                                 periodic_steps=10**9, backups=0, dumps=1, ranks=ranks,
                                 rank_gib=rank_gib, node_gib=16 * rank_gib)
    left_plan, right_plan = (model_plans[model] for model in "lq")
    if (not matches(left_plan["start_aexp"], right_plan["start_aexp"])
            or not matches(left_plan["scheduled_aout"], right_plan["scheduled_aout"])
            or transports["l"] != transports["q"]):
        raise ValueError("The L13 restart would use mismatched epochs or hydro transport")
    # The archived scale factors differ at roundoff. Request one identical aout.
    target = right_plan["scheduled_aout"]
    text = texts["l"]
    texts["l"] = replace(text, "aout", format(left_plan["scheduled_aout"], ".17g"),
                         format(target, ".17g"))
    left_plan["scheduled_aout"] = target
    free = shutil.disk_usage(base / "runs").free
    required = 2 * sum(p["estimated_dump_bytes"] for p in model_plans.values()) + 8 * GIB
    ready = free > required and all(p["passes_time"] and p["passes_memory"] for p in model_plans.values())
    for model, text in texts.items():
        (output / f"{model}.nml").write_text(text)
    return dict(stage=stage, ready=ready, models=model_plans, hydro_transport=transports["l"],
                free_bytes=free, required_free_bytes=required)


def audit(model, parent, path, directory, policy):
    before = read(parent / "summary.json")
    after = read(directory / "summary.json")
    deck = (directory / "effective.nml").read_text()
    ranks = policy["ranks"]
    cdm = policy["expected_cdm"]
    writer = check_snapshot(path, after, model, ranks, deck)
    if not before["step"] < after["step"] <= policy["nstepmax"]:
        raise ValueError("The saved coarse step is outside the planned interval")
    initial = parent / "output_00001/data_00001.h5"
    pre_stellar = not any(before[key] for key in ("active_stars", "cumulative_births", "sinks"))
    result = transition(initial, path, cdm, ranks, directory, before, after,
                        pre_stellar_writer=ranks if pre_stellar else None)
    return dict(writer=writer, population=result, stellar_mass=stellar_budget(path, result))


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run without Python optimization")
    mode, *args = sys.argv[1:]
    if mode == "plan":
        root, stage, left, right = args
        report = plan(Path(root), stage, left, right, read_accounting("accounting.psv"), Path.cwd())
    elif mode == "audit":
        model, parent, outfile, policy = args
        report = audit(model, Path(parent), Path(outfile), Path.cwd(), read(Path(policy)))
    else:
        raise ValueError(mode)
    print(json.dumps(report, indent=2, allow_nan=False))
