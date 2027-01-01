"""Prepare same-layout continuations of the matched G451 pairs."""
import json
import math
from pathlib import Path
import re
import shutil
import sys

import h5py

from g451_budget import interval, measured_series, project
from g451_l13_continue import GIB, L12, MAX_HOURS, l13_layout, mpi_accounting
from g451_l13_history import (
    EPOCHS, L12_AFTER_Z29, LATE_PREDECESSORS, MAX_OUTPUT_NUMBER, MIDPOINTS, PARENTS, PARTIAL_OUTPUTS,
    at_epoch, history, l12_origin_epoch, projection_decision,
)
from g451_population import DEFAULT_CAPTURE_LEDGER, stellar_budget, transition
from g451_rank_epoch import edit_hydro_transport, replace
from g451_resources import read_accounting
from g451_writer import check as check_writer


L13_SINK_CAPACITY = 2000  # Standard RAMSES capacity for a hydrodynamic volume.
SINK_BYTES_PER_SLOT = 8192  # Reserve for the sink arrays and scratch space at levels 8–20.
Q_PARTICLE_SLOTS_PER_RANK = 2**20
PARTICLE_BYTES_PER_SLOT = 256  # The fixed bundle allowance used in g451_first_audit.py.
L12_NEXT = {"l": "1802556", "q": "1802555"}
L12_REFERENCES = {
    "z59": ("extend", {"l": ("1804770", 572), "q": ("1804769", 480)}),
    "z49": ("step621", {"l": ("1804836", 772), "q": ("1804835", 621)}),
}
L12_Z49 = {model: job for model, (job, _) in L12_REFERENCES["z49"][1].items()}
Q39_REFERENCE_JOB, Q39_REFERENCE_RANKS = "1910324", 64
PARENT_EPOCH = {label: parents[0] for label, parents in PARENTS.items() if label in EPOCHS and label != "z71"}
PARENT_EPOCH["z49-tail"] = "z59"
PARENT_EPOCH.update({f"{target}-tail": midpoint for target, midpoint in MIDPOINTS.items()})
PARENT_EPOCH.update({f"{target}-continue": partial for partial, target in PARTIAL_OUTPUTS.items()})


def read(path):
    return json.loads(path.read_text())


def matches(value, expected):
    return math.isclose(value, expected, rel_tol=1.e-11)


def setting(deck, key):
    values = re.findall(rf"(?m)^[ \t]*{key}[ \t]*=[ \t]*([^\n]+)$", deck)
    if len(values) != 1:
        raise ValueError(f"Expected exactly one {key} assignment")
    return values[0].strip()


def sink_workspace(text, initial_level, *, late=False):
    old = int(setting(text, "nsinkmax"))
    if old <= 0:
        raise ValueError("Invalid sink workspace in the parent namelist")
    capacity = max(old, L13_SINK_CAPACITY) if initial_level == 13 or late else old
    return capacity, (capacity - old) * SINK_BYTES_PER_SLOT / GIB


def particle_workspace(text, model, initial_level, ranks, used, *, late=False):
    """Size the fixed QUMOND particle bundle from its busiest checkpoint rank."""
    if model != "q" or (initial_level != 13 and not late):
        return None, 0.
    override = re.findall(r"(?m)^[ \t]*npartmax[ \t]*=[ \t]*([^\n]+)$", text)
    if [value.strip() for value in override] not in ([], ["0"]) or setting(text, "npartmax_auto") != ".false.":
        raise ValueError("Expected a fixed QUMOND particle allocation set by nparttot")
    old = int(setting(text, "nparttot"))
    per_rank = old // ranks
    if per_rank < 1 or not isinstance(used, int) or not 0 <= used <= per_rank:
        raise ValueError("Checkpoint occupancy disagrees with its fixed particle capacity")
    new = max(per_rank, Q_PARTICLE_SLOTS_PER_RANK, 2 * used)
    return max(old, ranks * new), (new - per_rank) * PARTICLE_BYTES_PER_SLOT / GIB


def restart_deck(text, model, previous, target_a, step_limit, *, number=1, parent_limit=1024,
                 sink_capacity=None, particle_total=None):
    required = {
        "nrestart": str(number - 1), "nstepmax": str(parent_limit), "noutput": "1", "tout": "1.0d100",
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
            or not .01 < previous["aexp"] < target_a <= 1
            or not 0 < previous["step"] <= parent_limit or not previous["step"] < step_limit):
        raise ValueError("Invalid L13 parent or target clock")
    if number == 1:
        if re.search(r"(?im)^[ \t]*informat[ \t]*=", text):
            raise ValueError("Fresh L13 parent already declares a restart format")
        text = replace(text, "outformat", "'hdf5'", "'hdf5'\n informat=\"hdf5\"")
    elif setting(text, "informat") != '"hdf5"':
        raise ValueError("The parent did not use the native HDF5 restart format")
    if sink_capacity is not None:
        old_capacity = setting(text, "nsinkmax")
        if sink_capacity < int(old_capacity):
            raise ValueError("A restart cannot reduce the allocated sink capacity")
        if sink_capacity > int(old_capacity):
            text = replace(text, "nsinkmax", old_capacity, sink_capacity)
    if particle_total is not None:
        old_total = setting(text, "nparttot")
        if particle_total < int(old_total):
            raise ValueError("A restart cannot reduce its allocated particle capacity")
        if particle_total > int(old_total):
            text = replace(text, "nparttot", old_total, particle_total)
    for key, old, new in (("nrestart", number - 1, number), ("nstepmax", parent_limit, step_limit),
                          ("aout", epoch, format(target_a, ".17g"))):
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
        particles = handle["particles"]
        count = particles.attrs["npart_total"].item()
        if (record["step"] != summary["step"] or header["aexp"].item() != summary["aexp"]
                or header["levelmin"].item() != 8 or header["nlevelmax"].item() != 20
                or count != summary["particles"]):
            raise ValueError("Checkpoint header disagrees with archived inventory")
        counts = particles.get("npart_per_cpu")
        record["max_particles_per_rank"] = int(counts[:].max()) if counts is not None else (None if count else 0)
    return record


def l12_layout(parent, model, previous):
    policy = read(parent / "policy.json")
    reader = read(parent / "reader.json")
    ranks, rank_gib = L12[model][2], policy["allocated_gib_per_rank"]
    cdm = reader["inventory_cdm_count"]
    if (policy["ranks"] != ranks or policy["output_number"] != 1
            or not matches(policy["matched_aexp"], previous["aexp"])
            or reader["model"] != model or reader["initial_max_level"] != 12
            or type(rank_gib) is not int or rank_gib <= 0
            or type(cdm) is not int or (cdm <= 0 if model == "l" else cdm != 0)):
        raise ValueError("Expected the verified common-input L12 checkpoint")
    return ranks, rank_gib, cdm


def plan(base, stage, left, right, table, output, *, initial_level=13):
    if initial_level not in (12, 13):
        raise ValueError("Expected an L12 or L13 G451 initial hierarchy")
    prepared = base / "initial_conditions" / f"g451_reader_inputs_{stage}"
    capacity = read(prepared / "capacity.json")
    if capacity["target"] != "g451" or capacity["initial_ic_levels"] != [8, 13]:
        raise ValueError("Expected verified G451 L13 inputs")
    model_plans, texts, transports, parent_summaries = {}, {}, {}, {}
    for model, job in (("l", left), ("q", right)):
        _, first_id, low_ranks = L12[model]
        next_id = L12_NEXT[model]
        prev = base / "runs" / f"g451_l{initial_level}_epoch_{model}_{job}"
        first = read(base / "runs" / f"g451_epoch_{model}_{first_id}" / "summary.json")
        next_epoch = read(base / "runs" / f"g451_resume_{model}_{next_id}" / "summary.json")
        previous = read(prev / "summary.json")
        parent_summaries[model] = previous
        if any(row["model"] != model for row in (first, next_epoch, previous)):
            raise ValueError("Mixed gravity branches")
        if initial_level == 13:
            ranks, rank_gib = l13_layout(capacity, model)
            if read(prev / "capacity.json") != capacity:
                raise ValueError("L13 job used a different input layout")
            cdm = capacity["initial_lcdm_hierarchy"]["cdm"] if model == "l" else 0
        else:
            ranks, rank_gib, cdm = l12_layout(prev, model, previous)
        text = (prev / "effective.nml").read_text()
        transports[model] = [setting(text, key) for key in ("riemann", "slope_type")]
        record = check_snapshot(prev / "output_00001/data_00001.h5", previous, model, ranks, text)
        sink_capacity, sink_extra_gib = sink_workspace(text, initial_level)
        particle_total, particle_extra_gib = particle_workspace(
            text, model, initial_level, ranks, record.get("max_particles_per_rank"))
        allocation = cost(previous, first, next_epoch, mpi_accounting(table, job, ranks),
                          mpi_accounting(table, first_id, low_ranks),
                          mpi_accounting(table, next_id, low_ranks), rank_gib - sink_extra_gib - particle_extra_gib)
        target = next_epoch["aexp"]
        texts[model] = restart_deck(text, model, previous, target, allocation["nstepmax"],
                                    sink_capacity=sink_capacity, particle_total=particle_total)
        if initial_level == 12:
            allocation["measured_l12"] = allocation.pop("measured_l13")
        model_plans[model] = dict(**allocation, parent_job=job, parent=str(prev), writer=record,
                                 expected_cdm=cdm, start_aexp=previous["aexp"],
                                 start_step=previous["step"], noutput=1, scheduled_aout=target,
                                 periodic_steps=10**9, backups=0, dumps=1, ranks=ranks,
                                 hydro_transport=transports[model], sink_capacity=sink_capacity,
                                 sink_extra_gib_per_rank=sink_extra_gib,
                                 nparttot=particle_total, particle_extra_gib_per_rank=particle_extra_gib,
                                 rank_gib=rank_gib, node_gib=(16 if initial_level == 13 else ranks) * rank_gib,
                                 input_number=1, output_number=2,
                                 parent_marker=f"G451_L{initial_level}_EPOCH_VERIFIED {model}")
    left_plan, right_plan = (model_plans[model] for model in "lq")
    if (not matches(left_plan["start_aexp"], right_plan["start_aexp"])
            or not matches(left_plan["scheduled_aout"], right_plan["scheduled_aout"])
            or transports["l"] != transports["q"]):
        raise ValueError("The restart would use mismatched epochs or hydro transport")
    # The archived scale factors differ at roundoff. Request one identical aout.
    target = right_plan["scheduled_aout"]
    text = texts["l"]
    texts["l"] = replace(text, "aout", format(left_plan["scheduled_aout"], ".17g"),
                         format(target, ".17g"))
    left_plan["scheduled_aout"] = target
    free = shutil.disk_usage(base / "runs").free
    required = storage_needed(model_plans.values())
    fits_resources = free > required and all(p["passes_memory"] for p in model_plans.values())
    ready = fits_resources and all(p["passes_time"] for p in model_plans.values())
    output_label = "z71"
    if initial_level == 13 and fits_resources and not ready:
        measurements = {}
        for model, row in model_plans.items():
            previous = parent_summaries[model]
            parent = Path(row["parent"])
            background = checkpoint_background(parent / "output_00001/info_00001.txt", previous["aexp"])
            # The GRAFIC inputs start at z=99 and do not contain a native dump.
            start = dict(aexp=.01, step=0, checkpoint_bytes=previous["checkpoint_bytes"])
            measured = row["measured_l13"]
            timing = None
            if previous["step"] >= 14:
                job = row["parent_job"]
                bill = dict(table[job], JobIDRaw=job, ElapsedRaw=measured["elapsed_s"])
                timing = measured_series(parent, model, 1, bill, previous, row["ranks"], 0, start["aexp"])
            measurements[model] = dict(start=start, saved=previous, recent=measured, background=background,
                                       timing=timing, rank_gib=(row["rank_gib"] - row["sink_extra_gib_per_rank"]
                                                               - row["particle_extra_gib_per_rank"]))
        full = {model: forecast_restart(model, target=target, **data)
                for model, data in measurements.items()}
        if all(row["passes_time"] and row["passes_memory"] for row in full.values()):
            choice = target, full
        else:
            choice = budgeted_output(measurements, target)
        if choice is not None:
            scheduled, budgets = choice
            for model, row in model_plans.items():
                budget = budgets[model]
                # Keep the larger storage estimate from the calibrated L12 reference.
                budget["estimated_dump_bytes"] = max(row["estimated_dump_bytes"], budget["estimated_dump_bytes"])
                deck = replace(texts[model], "aout", format(target, ".17g"), format(scheduled, ".17g"))
                texts[model] = replace(deck, "nstepmax", row["nstepmax"], budget["nstepmax"])
                row.update(budget, scheduled_aout=scheduled)
            required = storage_needed(model_plans.values())
            ready = free > required
            if scheduled != target:
                output_label = "z71-part"
    for model, text in texts.items():
        (output / f"{model}.nml").write_text(text)
    return dict(stage=stage, ready=ready, models=model_plans, hydro_transport=transports["l"],
                output_label=output_label, free_bytes=free, required_free_bytes=required)


def forecast_restart(model, start, saved, recent, background, target, rank_gib, *,
                     from_a=None, timing=None, archived_rate=None, initial_level=13):
    """Forecast from the complete interval and the recent coarse updates."""
    steps_done = saved["step"] - start["step"]
    start_a = saved["aexp"] if from_a is None else from_a
    if steps_done <= 0 or not 0 < start["aexp"] < saved["aexp"] <= start_a < target <= 1:
        raise ValueError(f"Invalid completed L{initial_level} interval")
    span = interval(model, start_a, target, background)
    ratio = span / interval(
        model, start["aexp"], saved["aexp"], background)
    steps = math.ceil(steps_done * ratio)
    seconds = recent["elapsed_s"] * max(1., ratio)
    if timing is not None:
        observed, windows, clock = timing
        continuation = dict(observed, a=start_a)
        recent_projection = project([(continuation, windows, clock)], model, target)
        overhead = recent_projection["startup_and_tail_s"]
        mean_projection = overhead + (recent["elapsed_s"] - overhead) * ratio
        seconds = max(mean_projection, 3600 * recent_projection["longest_hours"])
        recent_steps = max(w["steps"] for w in recent_projection["windows"].values())
        steps = max(steps, recent_steps)
    if archived_rate is not None:
        seconds = max(seconds, archived_rate["seconds_per_clock"] * span)
        steps = max(steps, math.ceil(archived_rate["steps_per_clock"] * span))
    step_budget = math.ceil(1.5 * steps)
    hours = max(1, math.ceil(1.5 * seconds / 3600))
    size = math.ceil(saved["checkpoint_bytes"] * max(
        1., saved["checkpoint_bytes"] / start["checkpoint_bytes"]))
    return dict(estimated_steps=steps, estimated_hours=seconds / 3600,
                requested_hours=hours, nstepmax=saved["step"] + step_budget,
                estimated_dump_bytes=size, **{f"measured_l{initial_level}": recent},
                passes_time=hours <= MAX_HOURS and step_budget <= 1024,
                passes_memory=1.25 * recent["peak_rank_gib"] <= rank_gib)


def budgeted_output(measurements, target):
    """Find the most advanced common aout that fits both time and step budgets."""
    start = max(row["saved"]["aexp"] for row in measurements.values())
    lo, hi = start, target * (1 - 2.e-11)
    choice = None
    for _ in range(32):
        trial = (lo + hi) / 2
        if not lo < trial < hi:
            break
        forecasts = {m: forecast_restart(m, target=trial, **data) for m, data in measurements.items()}
        if all(row["passes_time"] and row["passes_memory"] for row in forecasts.values()):
            choice = (trial, forecasts)
            lo = trial
        else:
            hi = trial
    if choice is not None and not matches(start, choice[0]):
        return choice
    return None


def storage_needed(budgets):
    return 2 * sum(row["estimated_dump_bytes"] for row in budgets) + 8 * GIB


def forecast_tail(model, inputs, target, midpoint, first_dump):
    tail = forecast_restart(model, target=target, from_a=midpoint, **inputs)
    tail["estimated_dump_bytes"] = math.ceil(first_dump**2 / inputs["saved"]["checkpoint_bytes"])
    return tail


def preferred_split_fits(label, parent_stage, measurements, target, free):
    """Keep the existing planned midpoint when both of its intervals fit."""
    if EPOCHS[label] > EPOCHS["z4"] or parent_stage != PARENTS[label][0]:
        return False
    midpoint = EPOCHS["z59" if label == "z49" else MIDPOINTS[label]]
    budgets = []
    for model, inputs in measurements.items():
        first = forecast_restart(model, target=midpoint, **inputs)
        rest = forecast_tail(model, inputs, target, midpoint, first["estimated_dump_bytes"])
        budgets.extend((first, rest))
    return free > storage_needed(budgets) and all(b["passes_time"] and b["passes_memory"] for b in budgets)


def reference_a(runs, label):
    stage, models = L12_REFERENCES[label]
    reference = {m: read(runs / f"g451_{stage}_{m}_{job}" / "summary.json")
                 for m, (job, _) in models.items()}
    target = reference["q"]["aexp"]
    if (not all(reference[m]["model"] == m and reference[m]["step"] == models[m][1]
                for m in "lq")
            or not matches(reference["l"]["aexp"], target) or not matches(target, EPOCHS[label])):
        raise ValueError(f"Expected the verified common {label} reference")
    return target


def checkpoint_background(info, aexp):
    background = dict(tuple(field.strip() for field in row.split("=", 1))
                      for row in info.read_text().splitlines() if "=" in row)
    if not matches(float(background["aexp"]), aexp):
        raise ValueError("The saved background belongs to a different epoch")
    return background


def qumond_regrid_rate(log, end_step, timing):
    """Bound the cost of entering frequent mesh changes between z71 and z49.

    L12 runs 1802555 and 1804835 had median steps of 170.97 and 438.96 s
    after startup. Use their ratio only as a scheduling stress test. Remove
    the share of this increase already represented in each measured window.
    """
    ratio = 438.96 / 170.97
    changes = set()
    with log.open("rb") as stream:
        for line in stream:
            fields = line.split(maxsplit=2)
            if fields and fields[0] == b"RAR_QUMOND_MPI_REGRID_V1":
                step = int(fields[1])
                if step in changes:
                    raise ValueError("Duplicate QUMOND mesh change for one update")
                changes.add(step)
    windows = {}
    for length, row in timing[1].items():
        # measured_series omits the last (possibly shortened) update. The
        # regrid marker carries the pre-update step, one below the endpoint.
        count = sum(end_step-length-1 <= step < end_step-1 for step in changes)
        scale = ratio / (1. + (ratio-1.) * count / length)
        windows[length] = dict(changed=count, multiplier=scale,
                               seconds_per_clock=row["step_s"] * scale / row["advance"])
    if all(w["changed"] == n for n, w in windows.items()):
        return None
    return dict(source="L12_QUMOND_regrid_sensitivity", jobs=["1802555", "1804835"],
                median_ratio=ratio, windows=windows, steps_per_clock=0.,
                seconds_per_clock=max(w["seconds_per_clock"] for w in windows.values()))


def l12_z49_reference_rate(runs, model, ranks, background, table):
    """Measure the archived two-leg L12 timing from redshifts 71 to 49."""
    start = read(runs / f"g451_resume_{model}_{L12_NEXT[model]}" / "summary.json")
    finish_id, finish_step = L12_REFERENCES["z49"][1][model]
    finish = read(runs / f"g451_step621_{model}_{finish_id}" / "summary.json")
    if (start["model"] != model or finish["model"] != model
            or not at_epoch("z71", start["aexp"]) or not at_epoch("z49", finish["aexp"])
            or finish["step"] != finish_step or start["step"] >= finish_step):
        raise ValueError("Invalid archived L12 timing reference")
    jobs = [L12_REFERENCES["z59"][1][model][0], finish_id]
    seconds = sum(mpi_accounting(table, job, ranks)["elapsed_s"] for job in jobs)
    span = interval(model, start["aexp"], finish["aexp"], background)
    return dict(jobs=jobs, seconds_per_clock=seconds / span, steps_per_clock=(finish_step - start["step"]) / span)


def l12_reference_rate(runs, model, ranks, background, table, target):
    """Use a completed LLF interval as an additional timing floor in QUMOND."""
    rate = l12_z49_reference_rate(runs, model, ranks, background, table)
    if target == "z49" or model != "q":
        return rate

    earlier = read(runs / f"g451_step621_q_{L12_Z49['q']}" / "summary.json")
    reference = runs / f"g451_z39_q_{Q39_REFERENCE_JOB}"
    final, policy = (read(reference / name) for name in ("summary.json", "policy.json"))
    if (final["model"] != model or not at_epoch("z39", final["aexp"])
            or policy["hydro_transport"] != "llf_sonic_minmod"
            or earlier["step"] != policy["start_step"] or not earlier["step"] < final["step"]):
        raise ValueError("Invalid archived QUMOND LLF interval")
    span = interval(model, earlier["aexp"], final["aexp"], background)
    measured = mpi_accounting(table, Q39_REFERENCE_JOB, Q39_REFERENCE_RANKS)
    rank_scaled = measured["elapsed_s"] * Q39_REFERENCE_RANKS / ranks
    return dict(jobs=[*rate["jobs"], Q39_REFERENCE_JOB],
                seconds_per_clock=max(rate["seconds_per_clock"], rank_scaled / span),
                steps_per_clock=max(rate["steps_per_clock"], (final["step"] - earlier["step"]) / span),
                llf_reference=dict(job=Q39_REFERENCE_JOB, ranks=Q39_REFERENCE_RANKS, **measured,
                                   ideal_rank_scaled_elapsed_s=rank_scaled))


def fixed_epoch(base, stage, left, right, table, output, *,
                destination="z49", initial_level=13, origin=None):
    """Continue the pair from verified checkpoints at a shared scale factor."""
    if initial_level == 12 and destination.removesuffix("-continue") not in ("z49", "z39", "z29", *L12_AFTER_Z29):
        raise ValueError("Unexpected matched L12 continuation epoch")
    prepared = base / "initial_conditions" / f"g451_reader_inputs_{stage}"
    capacity = read(prepared / "capacity.json")
    if capacity["target"] != "g451" or capacity["initial_ic_levels"] != [8, 13]:
        raise ValueError("Expected verified G451 L13 inputs")

    runs = base / "runs"
    label = destination.removesuffix("-tail").removesuffix("-continue")
    goal = label.removesuffix("-mid")
    parent_stage = PARENT_EPOCH[destination]
    if initial_level == 12:
        origin = l12_origin_epoch(goal, origin)
        if not destination.endswith("-continue"):
            parent_stage = origin
    elif origin is not None:
        raise ValueError("An explicit origin is only supported for the L12 restart")
    target = reference_a(runs, label) if label in L12_REFERENCES else EPOCHS[label]
    tail_target = EPOCHS[goal] if goal != label else None
    if destination == "z59":
        tail_target = reference_a(runs, "z49")

    model_plans, decks, transports, tail, measurements = {}, {}, {}, {}, {}
    for model, job in (("l", left), ("q", right)):
        number, ancestry = history(runs, parent_stage, model, job, initial_level=initial_level)
        if number == MAX_OUTPUT_NUMBER:
            raise ValueError("The next G451 dump would exceed the RAMSES output number")
        parent, (start_stage, start_path) = ancestry[0][1], ancestry[1]
        root_run = ancestry[-1][1]
        parent_policy = read(parent / "policy.json")
        previous_origin = parent_policy.get("l12_origin")
        if initial_level == 13:
            if read(root_run / "capacity.json") != capacity:
                raise ValueError("L13 history used a different input layout")
            ranks, rank_gib = l13_layout(capacity, model)
            cdm = capacity["initial_lcdm_hierarchy"]["cdm"] if model == "l" else 0
        else:
            ranks, rank_gib, cdm = l12_layout(root_run, model, read(root_run / "summary.json"))
            if (parent_policy["ranks"] != ranks or parent_policy["rank_gib"] != rank_gib
                    or parent_policy["expected_cdm"] != cdm):
                raise ValueError("L12 continuation changed its verified layout")
            if parent_stage.endswith("-part") and l12_origin_epoch(goal, previous_origin) != origin:
                raise ValueError("The G451 partial restart changed its L12 source epoch")
        saved, start = read(parent / "summary.json"), read(start_path / "summary.json")
        if (any(row["model"] != model for row in (saved, start))
                or not at_epoch(parent_stage, saved["aexp"], initial_level=initial_level, origin=previous_origin)
                or not at_epoch(start_stage, start["aexp"], initial_level=initial_level, origin=previous_origin)
                or not matches(saved["aexp"], parent_policy["scheduled_aout"])
                or saved["step"] > parent_policy["nstepmax"]
                or start["step"] != parent_policy["start_step"]
                or not matches(start["aexp"], parent_policy["start_aexp"])):
            raise ValueError("G451 restart history disagrees with its plan")

        text = (parent / "effective.nml").read_text()
        transports[model] = [setting(text, key) for key in ("riemann", "slope_type")]
        snapshot = parent / f"output_{number:05d}/data_{number:05d}.h5"
        record = check_snapshot(snapshot, saved, model, ranks, text)
        info = snapshot.with_name(f"info_{number:05d}.txt")
        background = checkpoint_background(info, saved["aexp"])
        measured = mpi_accounting(table, job, ranks)
        timing = None
        if saved["step"] - start["step"] >= 14:
            bill = dict(table[job], JobIDRaw=job, ElapsedRaw=measured["elapsed_s"])
            timing = measured_series(parent, model, number, bill, saved, ranks,
                                     start["step"], start["aexp"])
        late = goal in LATE_PREDECESSORS
        sink_capacity, sink_extra_gib = sink_workspace(text, initial_level, late=late)
        particle_total, particle_extra_gib = particle_workspace(
            text, model, initial_level, ranks, record.get("max_particles_per_rank"), late=late)
        archived_rate = None
        if initial_level == 12:
            archived_rate = l12_reference_rate(runs, model, ranks, background, table, goal)
        elif model == "q" and goal in ("z59", "z49") and timing is not None:
            archived_rate = qumond_regrid_rate(parent / "rank_0.log", saved["step"], timing)
        measurements[model] = dict(start=start, saved=saved, recent=measured, background=background,
                                   rank_gib=rank_gib - sink_extra_gib - particle_extra_gib, timing=timing,
                                   archived_rate=archived_rate, initial_level=initial_level)
        budget = forecast_restart(model, target=target, **measurements[model])
        if tail_target is not None:
            tail[model] = forecast_tail(model, measurements[model], tail_target, target,
                                        budget["estimated_dump_bytes"])
        decks[model] = restart_deck(text, model, saved, target, budget["nstepmax"],
                                    number=number, parent_limit=parent_policy["nstepmax"],
                                    sink_capacity=sink_capacity, particle_total=particle_total)
        selected_transport = transports[model]
        if goal == "z39":
            if selected_transport == ["'hllc'", "1"]:
                decks[model] = edit_hydro_transport(decks[model], "llf_sonic_minmod")
            elif selected_transport != ["'llf'", "9"]:
                raise ValueError("Unexpected parent hydro transport for the matched LLF restart")
            selected_transport = ["'llf'", "9"]
        elif goal in LATE_PREDECESSORS and selected_transport != ["'llf'", "9"]:
            raise ValueError("The late G451 restart requires the matched LLF transport")
        model_plans[model] = dict(**budget, parent_job=job, parent=str(parent), writer=record,
                                 expected_cdm=cdm, start_aexp=saved["aexp"],
                                 start_step=saved["step"], noutput=1, scheduled_aout=target,
                                 periodic_steps=10**9, backups=0, dumps=1, ranks=ranks,
                                 hydro_transport=selected_transport, sink_capacity=sink_capacity,
                                 sink_extra_gib_per_rank=sink_extra_gib,
                                 nparttot=particle_total, particle_extra_gib_per_rank=particle_extra_gib,
                                 rank_gib=rank_gib, node_gib=(16 if initial_level == 13 else ranks) * rank_gib,
                                 input_number=number, output_number=number + 1,
                                 parent_marker=f"G451_L{initial_level}_{parent_stage.upper()}_VERIFIED {model}")
        if initial_level == 12:
            model_plans[model]["l12_origin"] = origin
        if archived_rate is not None:
            model_plans[model]["archived_l12_rate"] = archived_rate
    if (not matches(model_plans["l"]["start_aexp"], model_plans["q"]["start_aexp"])
            or model_plans["l"]["input_number"] != model_plans["q"]["input_number"]
            or transports["l"] != transports["q"]):
        raise ValueError("The G451 restart would use mismatched epochs or hydro transport")
    free = shutil.disk_usage(base / "runs").free
    budgets = [*model_plans.values(), *tail.values()]
    required = storage_needed(budgets)
    enough_storage_and_memory = free > required and all(p["passes_memory"] for p in budgets)
    ready = enough_storage_and_memory and all(p["passes_time"] for p in budgets)
    output_label = label
    partial = f"{label}-part"
    full_target = None
    if (not ready and enough_storage_and_memory and partial in PARTIAL_OUTPUTS
            and (initial_level == 12 or not preferred_split_fits(label, parent_stage, measurements, target, free))):
        choice = budgeted_output(measurements, target)
        if choice is not None:
            aout, shortened = choice
            output_label = partial
            full_target = dict(aout=target, models={m: row.copy() for m, row in model_plans.items()})
            for model, row in model_plans.items():
                budget = shortened[model]
                revised = replace(decks[model], "aout", format(row["scheduled_aout"], ".17g"), format(aout, ".17g"))
                decks[model] = replace(revised, "nstepmax", row["nstepmax"], budget["nstepmax"])
                row.update(budget, scheduled_aout=aout)
            ready = True
    for model, deck in decks.items():
        (output / f"{model}.nml").write_text(deck)
    report = dict(stage=stage, ready=ready, models=model_plans, output_label=output_label,
                  hydro_transport=model_plans["l"]["hydro_transport"], parent_hydro_transport=transports["l"],
                  free_bytes=free, required_free_bytes=required)
    if tail:
        report["remaining_after_intermediate"] = dict(target_a=tail_target, models=tail)
    if full_target is not None:
        report["science_target_forecast"] = full_target
    return report


def audit(model, parent, path, directory, policy):
    before = read(parent / "summary.json")
    after = read(directory / "summary.json")
    deck = (directory / "effective.nml").read_text()
    parent_slots = int(setting((parent / "effective.nml").read_text(), "nsinkmax"))
    slots = int(setting(deck, "nsinkmax"))
    if not 0 < parent_slots <= slots or slots != policy["sink_capacity"]:
        raise ValueError("Inconsistent black hole capacity across the restart")
    ranks = policy["ranks"]
    cdm = policy["expected_cdm"]
    writer = check_snapshot(path, after, model, ranks, deck)
    if not before["step"] < after["step"] <= policy["nstepmax"]:
        raise ValueError("The saved coarse step is outside the planned interval")
    number = policy.get("input_number", 1)
    initial = parent / f"output_{number:05d}/data_{number:05d}.h5"
    pre_stellar = not any(before[key] for key in ("active_stars", "cumulative_births", "sinks"))
    result = transition(initial, path, cdm, ranks, directory, before, after,
                        pre_stellar_writer=ranks if pre_stellar else None,
                        parent_sink_capacity=parent_slots, sink_capacity=slots,
                        capture_ledger=directory / DEFAULT_CAPTURE_LEDGER)
    return dict(writer=writer, population=result, stellar_mass=stellar_budget(path, result))


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run without Python optimization")
    mode, *args = sys.argv[1:]
    if mode in ("plan", "plan-l12-z71"):
        root, stage, left, right = args
        initial_level = 12 if mode == "plan-l12-z71" else 13
        report = plan(Path(root), stage, left, right, read_accounting("accounting.psv"), Path.cwd(),
                      initial_level=initial_level)
    elif mode.startswith("plan-"):
        root, stage, left, right, *source = args
        origin = None
        if source:
            origin, = source
        initial_level = 12 if mode.startswith("plan-l12-") else 13
        destination = mode.removeprefix("plan-").removeprefix("l12-")
        report = fixed_epoch(Path(root), stage, left, right, read_accounting("accounting.psv"),
                             Path.cwd(), destination=destination, initial_level=initial_level, origin=origin)
    elif mode == "audit":
        model, parent, outfile, policy = args
        report = audit(model, Path(parent), Path(outfile), Path.cwd(), read(Path(policy)))
    else:
        raise ValueError(mode)
    print(json.dumps(report, indent=2, allow_nan=False))
