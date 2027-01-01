"""Reconstruct the failed Python comparison from the archived small JSON reports."""
from pathlib import Path
import hashlib
import json
import os
import sys

tools = Path(__file__).resolve().parents[2] / "tools"
source = Path("/gpfs/kjhan/RAR_QUMOND/analysis/g451_q_transition_check_1921495")
os.chdir(source)  # archived Hilbert definition required by g451_live_epoch_check
sys.path.insert(0, str(tools))
sys.path.insert(1, str(tools.parents[1] / "tests"))
from g451_q_transition import reference_metrics

reference = Path("reference.json").read_text()
assert reference == (tools.parent / "results/g451_live_epoch_check_1899696/b.json").read_text()
expected = reference_metrics(reference)
for epoch in ("mid", "end"):
    assert set(expected[epoch]["clouds"]) == {-1, -2}
assert json.loads(json.dumps(expected, allow_nan=False)) == json.loads(reference)
report = {}
for branch in ("l12", "l13", "fallback"):
    path = Path(branch) / "comparison.json"
    data = json.loads(path.read_text())
    assert not json.loads(path.with_name("diagnostic.json").read_text())["matches_original_metrics"]
    # The worker appends two population summaries after the equality test.
    del data["continuous"], data["restart"]
    for epoch in ("mid", "end"):
        groups = data[epoch]["clouds"]
        assert set(groups) == {"-1", "-2"}
        data[epoch]["clouds"] = {int(k): v for k, v in groups.items()}
    assert data != json.loads(reference) and data == expected
    data["end"]["clouds"][-1]["count"] -= 1
    assert data != expected
    report[branch] = dict(comparison_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                          reproduced_mismatch=True, exact_after_key_conversion=True,
                          altered_particle_count_rejected=True)
print(json.dumps(report, indent=2))
