"""Exercise 1921437's HLLC to LLF scheduling with accounting and small fixtures only."""
import bisect
import csv
import hashlib
from io import BytesIO
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import tempfile
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent
REPO = RESULTS.parents[1]
PRIOR = RESULTS / "g451_z49_rehearsal_1919917"
REG = RESULTS / "g451_z49_regrid_budget_1921437"
sys.path.insert(0, str(PRIOR))
import replay as old


def stage(folder):
    with (REG / "registration.psv").open() as handle:
        pin, = [row for row in csv.DictReader(handle, delimiter="|") if row["new"] == "1921437"]
    rev = pin["revision"]
    assert pin["arguments"].split() == ["plan", "1914681", *old.JOBS.values()]
    git = ["git", "-C", REPO]
    script = subprocess.check_output([*git, "show", rev + ":provenance/tools/g451_l13_restart.sbatch"])
    assert hashlib.sha256(script).hexdigest() == pin["script_sha256"]
    body = script.decode().split("modules(){\n", 1)[1].split("\n}", 1)[0]
    names, = re.findall(r"for f in ([\w\s]+); do", body.replace("\\\n", " "))
    paths = ["provenance/tools/" + name + ".py" for name in names.split()]
    content = subprocess.check_output([*git, "archive", "--format=tar", rev, *paths])
    with tarfile.open(fileobj=BytesIO(content)) as archive:
        for name in paths:
            (folder / Path(name).name).write_bytes(archive.extractfile(name).read())
    sys.path.insert(0, str(folder))
    return rev


def read_llf(planner):
    from g451_budget import completed_updates
    folder = old.BASE / "runs/g451_z39_q_1910324"
    assert (folder / "COMPLETE").read_text().strip() == "G451_Z39_VERIFIED q"
    assert not (folder / "FAILED").exists()

    def checked(name, manifest="artifacts.sha256"):
        b = (folder / name).read_bytes()
        assert hashlib.sha256(b).hexdigest() + "  " + name in (folder / manifest).read_text().splitlines()
        return b

    policy, saved = (json.loads(checked(name)) for name in ("policy.json", "summary.json"))
    checked("logs.sha256")
    log = checked("rank_0.log", "logs.sha256")
    assert policy["start_step"] == 621 and saved["step"] == 779
    assert policy["reader_ranks"] == 64 and policy["hydro_transport"] == "llf_sonic_minmod"
    assert planner.matches(policy["start_aexp"], planner.EPOCHS["z49"])
    assert saved["model"] == "q" and planner.matches(saved["aexp"], planner.EPOCHS["z39"])
    rows = [row for row in completed_updates(log.splitlines(keepends=True), "q") if row[0] <= 779]
    assert [r[0] for r in rows] == list(range(622, 780))
    assert planner.matches(rows[-1][1], saved["aexp"])
    bills = planner.read_accounting(RESULTS / "g451_z39_q_diagnosis_1913386/q_parent_accounting.psv")
    wall = planner.mpi_accounting(bills, "1910324", 64)["elapsed_s"]
    assert wall >= rows[-1][2]
    q = [(a, t - prev) for (_, a, t), prev in zip(rows, [0.] + [r[2] for r in rows[:-1]])]
    assert all(t > 0 for a, t in q) and all(x[0] < y[0] for x, y in zip(q, q[1:]))
    # Only a two-step LLF32 probe is available for LCDM. Use its actual advance
    # and charge the measured first-step excess at every restart.
    l = planner.read(RESULTS / "g451_llf32_restart_1913181/comparison.json")
    assert (l["input_step"], l["tested_ranks"], l["completed_updates"]) == (772, 32, 2)
    assert l["hydro_transport"] == "llf_sonic_minmod"
    a0, a1 = planner.EPOCHS["z49"], planner.EPOCHS["z39"]
    step = math.log(l["comparisons"]["after_cooling"]["final_aexp"] / a0) / 2
    seconds = l["seconds_per_update"]["candidate"]
    n = math.ceil(math.log(a1 / a0) / step)
    samples = [(min(a1, a0 * math.exp(i * step)), seconds[int(i > 1)]) for i in range(1, n + 1)]
    speeds = planner.read(RESULTS / "g451_llf_outlook_1921718/pilot.json")["llf_reference"]
    assert speeds["l"]["source"] == "two_step_probe_1913181_excludes_startup_and_io"
    assert speeds["q"]["source"] == "completed_llf64_1910324"
    return ({"l": (samples, 0.), "q": (q, wall - rows[-1][2])},
            {m: speeds[m]["speedup"] for m in "lq"},
            dict(l_probe_updates=2, l_inferred_steps=n, q_log_sha256=hashlib.sha256(log).hexdigest(),
                 q_updates=len(q), q_mpi_s=wall, q_tail_s=wall-rows[-1][2]))


def prefix(root, planner, table, rows):
    old.setup(root, planner, table)
    # Share the six immutable timing anchors staged by old.prior.
    for anchor in (root.parent / "runs").iterdir():
        (root / "runs" / anchor.name).symlink_to(anchor, target_is_directory=True)
    plan = planner.plan(root, "1914681", *old.JOBS.values(), table, root)
    assert plan["ready"] and plan["output_label"] == "z71"
    scale = {m: plan["models"][m]["estimated_hours"] * 3600 / rows[m, "z71"][2] for m in "lq"}
    ids = old.replay(root, planner, table, rows, plan, "z71", 2, scale)
    first = planner.fixed_epoch(root, "1914681", *ids, table, root, destination="z49")
    legs = old.segmented(root, planner, table, rows, first, scale)
    assert legs == planner.read(PRIOR / "revised.json")["legs"]
    ids = []
    for m in "lq":
        last, = (root / "runs").glob(f"g451_l13_z49_{m}_*")
        ids.append(last.name.split("_")[-1])
    to71 = max(x["estimated_hours"] for x in plan["models"].values())
    to49 = to71 + sum(max(x["replay_h"] for x in leg["models"].values()) for leg in legs)
    return ids, legs[-1]["output"], scale, dict(z71=to71, z49=to49)


def slice_steps(samples, start, stop, tail):
    """Charge a full update when a scheduled endpoint cuts a step."""
    axis = [a for a, t in samples]
    lo = bisect.bisect_right(axis, start + 1.e-13)
    hi = bisect.bisect_left(axis, stop - 1.e-13)
    assert 0 <= lo <= hi < len(axis)
    ticks = []
    total = 0.
    for index in range(lo, hi + 1):
        a, seconds = samples[index]
        total += max(samples[0][1], seconds) if index == lo else seconds
        ticks.append((stop if index == hi else a, total))
    return ticks, total + tail


def next_leg(root, planner, ids, table, number):
    """After a short final leg, confirm the pair can make progress toward z=29."""
    next_plan = planner.fixed_epoch(root, "1914681", *ids, table, root, destination="z29")
    if not next_plan["ready"]:
        next_plan = planner.fixed_epoch(root, "1914681", *ids, table, root, destination="z29-mid")
    assert next_plan["ready"] and next_plan["output_label"] in ("z29-part", "z29-mid", "z29")
    assert next_plan["parent_hydro_transport"] == next_plan["hydro_transport"] == ["'llf'", "9"]
    a = next_plan["models"]["q"]["scheduled_aout"]
    assert planner.EPOCHS["z39"] < a <= planner.EPOCHS["z29"]
    legs = {}
    for m, job in zip("lq", ids):
        data = next_plan["models"][m]
        assert data["scheduled_aout"] == a and data["input_number"] == number
        assert data["parent_job"] == job and data["output_number"] == number + 1
        assert data["backups"] == 0 and data["noutput"] == data["dumps"] == 1
        assert data["requested_hours"] <= 46 and data["start_step"] < data["nstepmax"]
        assert data["sink_capacity"] >= planner.L13_SINK_CAPACITY
        text = (root / f"{m}.nml").read_text()
        assert int(planner.setting(text, "nrestart")) == number
        assert float(planner.setting(text, "aout")) == a
        assert planner.setting(text, "use_mond") == (".true." if m == "q" else ".false.")
        assert int(planner.setting(text, "nsinkmax")) == data["sink_capacity"]
        if m == "q":
            assert int(planner.setting(text, "nparttot")) >= data["ranks"] * planner.Q_PARTICLE_SLOTS_PER_RANK
        legs[m] = dict(requested_h=data["requested_hours"], nrestart=number,
                       sink_capacity=data["sink_capacity"], nparttot=data["nparttot"])
    return dict(conditional_on_continue_hydro=True, label=next_plan["output_label"], z=1/a-1, models=legs)


def trial(root, planner, table, rows, samples, ratios):
    root.mkdir()
    ids, number, scale, cumulative = prefix(root, planner, table, rows)
    factors = {m: scale[m] * ratios[m] for m in "lq"}
    legs = []
    mode = "z39"
    for output in range(number + 1, number + 16):
        plan = planner.fixed_epoch(root, "1914681", *ids, table, root, destination=mode)
        if not plan["ready"] and mode == "z39":
            plan = planner.fixed_epoch(root, "1914681", *ids, table, root, destination="z39-mid")
        label = plan["output_label"]
        assert plan["ready"] and label in ("z39", "z39-mid", "z39-part")
        assert plan["hydro_transport"] == ["'llf'", "9"]
        assert plan["parent_hydro_transport"] == (["'llf'", "9"] if legs else ["'hllc'", "1"])
        a = plan["models"]["q"]["scheduled_aout"]
        case = dict(label=label, output=output, a=a, z=1/a-1, models={})
        pairs = {}
        for m, arm in plan["models"].items():
            text = (root / f"{m}.nml").read_text()
            assert [planner.setting(text, name) for name in ("riemann", "slope_type")] == ["'llf'", "9"]
            assert arm["scheduled_aout"] == a and arm["output_number"] == output
            assert arm["dumps"] == arm["noutput"] == 1 and arm["backups"] == 0
            assert int(planner.setting(text, "noutput")) == 1 and float(planner.setting(text, "aout")) == a
            assert all(int(planner.setting(text, key)) == 10**9 for key in ("foutput", "fbackup"))
            assert arm["requested_hours"] <= 46
            sequence, tail = samples[m]
            ticks, duration = slice_steps(sequence, arm["start_aexp"], a, tail)
            entries = [(i, epoch, t) for i, (epoch, t) in enumerate(ticks, start=arm["start_step"] + 1)]
            pairs[m, label] = ("fixture", entries, duration)
            hours = duration * factors[m] / 3600
            case["models"][m] = dict(updates=len(ticks), replay_h=hours, requested_h=arm["requested_hours"],
                                      step_margin=arm["nstepmax"]-entries[-1][0],
                                      spare_h=arm["requested_hours"]-hours, dump_bytes=arm["estimated_dump_bytes"])
        legs.append(case)
        if any(y["spare_h"] <= 0 or y["step_margin"] < 0 for y in case["models"].values()):
            return dict(status="would_overrun", legs=legs, ratios=ratios)
        ids = old.replay(root, planner, table, pairs, plan, label, output, factors)
        for model, job in zip("lq", ids):
            n, chain = planner.history(root / "runs", label, model, job)
            assert n == output == len(chain)
        if label == "z39":
            assert planner.matches(a, planner.EPOCHS["z39"])
            pair_mpi_h = sum(max(x["replay_h"] for x in leg["models"].values()) for leg in legs)
            cumulative["z39"] = cumulative["z49"] + pair_mpi_h
            return dict(status="fits", ratios=ratios, factors=factors, legs=legs,
                        next_leg=next_leg(root, planner, ids, table, output),
                        pair_mpi_h=pair_mpi_h, cumulative_mpi_h_from_first_pair=cumulative,
                        checkpoint_bytes=sum(x["dump_bytes"] for leg in legs for x in leg["models"].values()))
        mode = "z39-tail" if label == "z39-mid" else "z39-continue"
    raise RuntimeError("Unfinished z39 schedule")


def main():
    assert __debug__ and json.loads((old.BASE/"project_identity.json").read_text())["source_root"] == str(REPO.parents[1])
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        rev = stage(base)
        import g451_l13_restart as planner
        table = planner.read_accounting(RESULTS / "g451_z71_rehearsal_1919917/l12.psv")
        table.update(planner.read_accounting(PRIOR / "later.psv"))
        (base / "runs").mkdir()
        rows, _ = old.prior(base, planner, table)
        samples, ratios, source = read_llf(planner)
        reader = planner.measured_series

        def timed(path, model, number, bill, state, *args):
            return reader(path, model, number, bill, dict(state, checkpoint_bytes=len(b"fixture")), *args)

        with (patch.object(planner, "check_snapshot", return_value={"max_particles_per_rank": 0}),
              patch.object(planner.shutil, "disk_usage", return_value=type("Disk", (), {"free": 2**50})),
              patch.object(planner, "measured_series", side_effect=timed)):
            cases = {key: trial(base/key, planner, table.copy(), rows, samples, speeds)
                     for key, speeds in (("overlap", ratios), ("linear", dict(l=4., q=4.)))}
        print(json.dumps(dict(revision=rev, source=source, cases=cases,
                              scope="Scheduling test only. Forecasts exclude queue time and LCDM output overhead."),
                         indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
