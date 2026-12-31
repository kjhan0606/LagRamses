"""Cost of the next G451 zoom segment, using only completed steps and Slurm accounting."""
import csv
import json
from math import ceil, isclose, log, sqrt
from pathlib import Path
import shutil
import sys

from scipy.integrate import quad

from zoom_checkpoint_outlook import CLOCK

# Stage, output number, completion marker, LCDM job, QUMOND job.
RUNS = [
    ("resume", 2, "RESUMED", 1802556, 1802555),
    ("extend", 3, "EXTENDED", 1804770, 1804769),
    ("step621", 4, "STEP621", 1804836, 1804835),
    ("z39", 5, "Z39", 1804895, 1907888),
]
LIMIT = 46 * 3600


def series(path, model, number, bill, *, ranked=False, fixed_parent=False):
    """Read only the updates ending at the saved state, including the restart cost."""
    state = json.loads((path / "summary.json").read_text())
    policy = json.loads((path / "policy.json").read_text())
    ranks = 8 if model == "l" else 16
    if fixed_parent and policy['route'] in ('recover64', 'llf32'):
        from g451_rank_epoch import verify_l32_z39, verify_recovered_q39
        assert not ranked and number == 5
        if policy['route'] == 'llf32':
            assert model == 'l'
            verify_l32_z39(path)
        else:
            assert model == 'q'
            verify_recovered_q39(path)
        ranks = policy['reader_ranks']
    elif fixed_parent:
        from g451_rank_epoch import interval as route_interval, LAYOUT
        assert not ranked and number == policy['output_number']
        _, target, writer = route_interval(model, number-1, policy['route'])
        ranks = LAYOUT[model][3]
        assert policy['writer_ranks'] == writer and policy['reader_ranks'] == ranks
        assert target == policy['redshift'] and isclose(state['aexp'],1/(target+1),rel_tol=1.e-11)
    elif ranked:
        assert number == 6 and policy["route"] == "early" and policy["writer_ranks"] == ranks
        ranks *= 4
        assert policy["reader_ranks"] == ranks and policy["output_number"] == number
    assert policy["noutput"] == 1 and policy["expected_backups"] == 0
    return measured_series(path, model, number, bill, state, ranks,
                           policy["start_step"], policy["start_aexp"])


def completed_updates(lines, model):
    """Yield the step, scale factor and cumulative wall time of complete updates."""
    key = b"after_cooling" if model == "l" else b"after_native_birth"
    pending = None
    for line in lines:
        if not line.endswith(b"\n"):
            break
        if b"RAR_GLOBAL_INVENTORY_V1" + key in line:
            if pending is not None:
                raise ValueError("A new G451 inventory preceded the previous step's clock")
            _, step, epoch, *_ = line.split()
            pending = int(step) + 1, float(epoch)
        stamp = CLOCK.search(line)
        if stamp and pending is not None:
            yield (*pending, float(stamp[1]))
            pending = None


def measured_series(path, model, number, bill, state, ranks, start_step, start_a):
    """Measure complete updates following a verified initial state or restart."""
    assert bill["State"] == "COMPLETED" and int(bill["AllocCPUS"]) == ranks
    assert state["model"] == model
    elapsed = int(bill["ElapsedRaw"])
    prefix = f"output_{number:05d}"
    saved = path / prefix / f"data_{number:05d}.h5"
    assert saved.stat().st_size == state["checkpoint_bytes"] and not saved.is_symlink()
    info = saved.with_name(f"info_{number:05d}.txt")
    head = dict(tuple(s.strip() for s in row.split("=", 1))
                for row in info.read_text().splitlines() if "=" in row)
    assert int(head["ncpu"]) == ranks and int(head["nstep_coarse"]) == state["step"]
    assert isclose(float(head["aexp"]), state["aexp"], rel_tol=1.e-11)
    rows = [(start_step, start_a, 0.)]
    with (path / "rank_0.log").open("rb") as log_file:
        for n, a, wall in completed_updates(log_file, model):
            assert rows[-1][0]+1 == n and rows[-1][1] < a and rows[-1][2] < wall
            rows.append((n, a, wall))
            if n == state["step"]:
                break
    n, a, wall = rows[-1]
    assert n == state["step"] and isclose(a, state["aexp"], rel_tol=1.e-11)
    assert len(rows) >= 15 and elapsed >= wall
    # Periodic outputs may run one extra update. Keep it in the wall budget only.
    record = dict(job=int(bill["JobIDRaw"]), start_step=rows[0][0], end_step=n,
                  start_a=rows[0][1], a=a, elapsed_s=elapsed, first_s=rows[1][2],
                  after_endpoint_s=elapsed-wall, bytes=state["checkpoint_bytes"],
                  stars=state["active_stars"], sinks=state["sinks"])
    recent = {}
    for window in (4, 12):
        # The final aout may shorten the last increment, so use the previous
        # complete interval for both the integration rate and step cost.
        left, right = rows[-window-2], rows[-2]
        cost = (right[2]-left[2])/window
        recent[window] = dict(step_s=cost, advance=interval(model, left[1], right[1], head)/window)
    return record, recent, head


def interval(model, a, b, head):
    assert 0 < a < b
    if model == "l":
        return log(b/a)
    om, ok, ol = (float(head[k]) for k in ("omega_m", "omega_k", "omega_l"))
    return quad(lambda x: 1/sqrt(x**3*(om + ok*x + ol*x**3)), a, b)[0]


def project(series_so_far, model, target, factor=1., *, step_limit=512):
    state, recent, head = series_so_far[-1]
    delta = interval(model, state["a"], target, head)
    overhead = max(r["first_s"] + r["after_endpoint_s"] for r, _, _ in series_so_far)
    windows = {}
    for n, rate in recent.items():
        # Report both continuous and integer counts near a step boundary.
        steps = delta/rate["advance"]
        count = ceil(steps)
        seconds = overhead + (count-1)*rate["step_s"]
        windows[n] = dict(**rate, equivalent_steps=steps, steps=count, hours=seconds/3600)
    high = max(w["hours"] for w in windows.values())
    cap = max(w["steps"] for w in windows.values())
    return dict(target_a=target, startup_and_tail_s=overhead, windows=windows,
                longest_hours=high, previous_max_ratio=factor, stress_hours=high*factor,
                below_limits=cap <= step_limit and high*factor*3600 < LIMIT)


def main(mode):
    with open("accounting.txt") as stream:
        bills = {int(r["JobIDRaw"]): r for r in csv.DictReader(stream, delimiter="|")}
    base = Path("/gpfs/kjhan/RAR_QUMOND/runs")
    result = {}
    for model, col in (("l", 3), ("q", 4)):
        past, errors = [], []
        for entry in RUNS:
            stage, number, marker = entry[:3]
            if mode == "history" and (number == 5 or entry[col] == 1804836):
                continue
            job = entry[col]
            path = base / f"g451_{stage}_{model}_{job}"
            assert (path / "COMPLETE").read_text().strip() == f"G451_{marker}_VERIFIED {model}"
            row = series(path, model, number, bills[job])
            state = row[0]
            if past:
                assert past[-1][0]["end_step"] == state["start_step"]
                assert isclose(past[-1][0]["a"], state["start_a"], rel_tol=1.e-11)
                # Condition on the known endpoint to test the cost model alone.
                estimated = project(past, model, state["a"])
                hours = state["elapsed_s"]/3600
                errors.append(dict(job=job, actual_hours=hours, forecast=estimated,
                                   ratio=hours/estimated["longest_hours"]))
            past.append(row)
        factor = max(1., max(e["ratio"] for e in errors))
        targets = {"z29": 1/30}
        if mode == "history":
            targets = {"z39": 1/40} if model == "q" else {}
            if model == "l":
                targets["step621"] = json.loads((base/"g451_step621_q_1804835/summary.json").read_text())["aexp"]
        else:
            assert isclose(past[-1][0]["a"], 1/40, rel_tol=1.e-11)
            deck = json.loads(Path(model, "policy.json").read_text())
            assert deck["start_step"] == past[-1][0]["end_step"]
            assert deck["scheduled_aout"] == 1/30 and deck["estimated_dump_bytes"] == past[-1][0]["bytes"]
        estimates = {key:project(past, model, t, factor) for key, t in targets.items()}
        result[model] = dict(segments=[r for r, _, _ in past], validation=errors, forecasts=estimates)
    expected = sum(r["segments"][-1]["bytes"] for r in result.values())
    print(json.dumps(dict(mode=mode, models=result, dump_pair_bytes=expected,
                          free_bytes=shutil.disk_usage(".").free, wall_limit_s=LIMIT),
                     allow_nan=False, indent=2))


if __name__ == "__main__":
    assert sys.argv[1] in ("history", "z29")
    main(sys.argv[1])
