"""Replay the mesh counts without opening any simulation snapshots."""
import hashlib
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"tools"))
from g451_budget import completed_updates
from g451_live_mesh import MESH, summarize

RUNS = Path("/gpfs/kjhan/RAR_QUMOND/runs")


def replay(name, model, *, limit=None):
    run = RUNS/name
    deck = (run/"effective.nml").read_text()
    assert re.findall(r"(?m)^\s*rar_birth_level=(\d+)", deck) == ["20"]
    assert re.findall(r"(?m)^\s*levelmax=(\d+)", deck) == ["20"]
    with (run/"rank_0.log").open("rb") as handle:
        raw = handle.read(16*1024*1024)
    assert len(raw) < 16*1024*1024
    if limit is not None:
        # Stop before the next update. The last completed update has a printed mesh.
        raw = raw[:list(MESH.finditer(raw))[limit-1].end()]
    h = hashlib.sha256(raw).hexdigest()
    if name not in ("g451_z39_l_1804895", "g451_z39_l_1913267"):
        assert h+"  rank_0.log" in (run/"logs.sha256").read_text().splitlines()
    rows = [dict(step=s, a=a, run_s=t) for s, a, t in completed_updates(raw.splitlines(keepends=True), model)]
    result = summarize(raw, model, rows)
    assert len(rows) == result["sampled_steps"]
    return dict(run=name, input_bytes=len(raw), sha256=h, report=result)


if __name__ == "__main__":
    assert __debug__
    current = json.loads((HERE/"status_live.json").read_text())["l"]
    live = replay("g451_z39_l_1913267", "l", limit=current["completed"])
    assert current["mesh_census"] == live["report"]
    q = replay("g451_z39_q_1910324", "q")
    state = json.loads((RUNS/q["run"]/"summary.json").read_text())
    last = q["report"]["latest"]
    assert [last[k] for k in ("leaves", "step", "stars", "sinks")] == [
        state[k] for k in ("leaves", "step", "active_stars", "sinks")]
    assert abs(last["a"]-state["aexp"]) < 1.e-12
    control = replay("g451_z39_l_1804895", "l")
    assert control["report"]["first_step_at_finest_level_in_sample"]["13"] == 839
    probe = replay("g451_z29_check_q_1913486", "q")
    print(json.dumps(dict(live=live, qumond=q, rejected_hllc_control=control, qumond_probe=probe),
                     indent=2, allow_nan=False))
