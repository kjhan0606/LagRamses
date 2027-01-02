"""Verify the QUMOND writer metadata and the log through its saved step."""
from pathlib import Path
import gzip
import hashlib
import json
import math
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled")

record = Path(__file__).resolve().parent
sys.path.insert(0, str(record.parent/"g451_l12_pair_1914122"))
import replay

run = Path("/gpfs/kjhan/RAR_QUMOND/runs/g451_l12_epoch_q_1914122")
assert not (run/"FAILED").exists()
assert (run/"COMPLETE").read_text().strip() == "G451_L12_EPOCH_VERIFIED q"
assert hashlib.sha256((run/"inputs.sha256").read_bytes()).hexdigest() == (
    "d18eac622c18632ae09733c4f6146a0ea15f733b7d861b5f97ffe972b4fcae81")

def checked(name):
    data = replay.sealed(run, name)
    assert data == (record/name).read_bytes()
    return data


state = json.loads(checked("summary.json"))
policy = json.loads(checked("policy.json"))
assert policy["reader_gate"] == "1914116" and policy["ranks"] == 16
assert policy["expected_dumps"] == 1 and policy["expected_backups"] == 0
assert policy["scheduled_aout"] == policy["matched_aexp"] == .011699877790578905
assert state["model"] == "q" and math.isclose(state["aexp"], policy["matched_aexp"], rel_tol=1.e-12)
assert all(state[k] == 0 for k in ("particles","active_stars","cumulative_births","sinks"))
assert sorted(p.name for p in run.glob("output_*")) == ["output_00001"]
assert not list(run.glob("backup_*"))
checkpoint = dict(line.split()[::-1] for line in checked("checkpoint.sha256").decode().splitlines())
snap = "output_00001/data_00001.h5"
assert (run/snap).resolve(strict=True) == run/snap and (run/snap).stat().st_size == state["checkpoint_bytes"]
assert len(checkpoint[snap]) == 64 and len(checkpoint) == 3
for name in ("info_00001.txt", "COMPLETE"):
    relative = "output_00001/"+name
    assert hashlib.sha256((run/relative).read_bytes()).hexdigest() == checkpoint[relative]
assert gzip.decompress((record/"info_00001.txt.gz").read_bytes()) == (run/"output_00001/info_00001.txt").read_bytes()
text, logs = replay.read_ranks(run, None)
assert {name: row["sha256"] for name,row in logs.items()} == {
    line.split()[1]: line.split()[0] for line in checked("logs.sha256").decode().splitlines()}
baseline = json.loads(replay.sealed(replay.PREVIOUS, "inventory.json", "checksums.sha256"))
clocks = list(replay.CLOCK.finditer(text))
n = state["step"]
assert len(clocks) >= n > 1
budget = replay.qumond(text[:clocks[n-1].end()], baseline)
last = budget["last"]
assert budget["completed"] == n
for name, field in (("a", "aexp"), ("gas", "gas_mass_box"), ("tracer_mass","tagged_mass_box")):
    assert math.isclose(last[name], state[field], rel_tol=1.e-10)
seconds = budget.pop("seconds")
reader = json.loads(checked("reader.json"))
assert reader["initial_max_level"] == 12 and reader["inventory_cdm_count"] == 0
assert reader["max_relative_qumond_solver_residual"] == budget["max_solver_residual"]
assert reader["inventory_scale_factor"] == budget["first"]["a"]
old = json.loads(replay.sealed(run, "archive_q.json", "inputs.sha256"))
assert old == json.loads((record/"archive_q.json").read_bytes())
assert old["model"] == state["model"] and old["aexp"] == state["aexp"]
assert old["active_stars"] == old["cumulative_births"] == old["sinks"] == 0
result = dict(integration=budget, solver_seconds_at_output=seconds[-1],
              elapsed_records_after_step=len(clocks)-n,
              last_twelve_seconds_per_step=(seconds[-1]-seconds[-13])/12,
              checkpoint_sha256_from_writer=checkpoint[snap])
print(json.dumps(result, indent=2, allow_nan=False))
