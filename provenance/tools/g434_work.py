"""Check a synchronized Group 434 run and the passive gravity-work estimates."""
import json
import math
from pathlib import Path
import re
import sys

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g434_verified_epoch import endpoint
from g434_slope_pair import check_start, measure


REFERENCE_STEPS = 38  # CFL 0.1 pilot, job 1792736


def load(name):
    return json.loads(Path(name).read_text())


def gate(previous, matched, target):
    assert previous["covers_reference"] and previous["status"] == "no_recorded_alert_over_reference_span"
    ref = previous["trial"]
    assert len(ref["aexp"]) == REFERENCE_STEPS and not ref["levels"] and not ref["nonpositive_global_reports"]
    assert ref["aexp"][-1] >= previous["reference"]["aexp"][-1]
    assert ref["aexp"][-1] < matched["aexp"]
    assert matched["file"] == str(target)
    with h5py.File(target) as f:
        h = f["header"].attrs
        assert h["nstep_coarse"].item() == h["qumond_source_generation"].item() == 195
        assert h["qumond_previous_step"].item() == 194 and h["qumond_sync_schema"].item() == 2
        assert h["aexp"].item() == matched["aexp"] == 0.015019007540725183
    return ref


def budget(logs, steps):
    entries = {}
    for owner, log in enumerate(logs, 1):
        for line in log.splitlines():
            if "G434_WORK_V1" not in line:
                continue
            row = line.split()
            assert row[0] == "G434_WORK_V1" and len(row) == 21
            step, lev, rank, mask, n, raw, alt, gained, lost, bad = map(int, row[1:11])
            vals = list(map(float, row[11:]))
            assert all(map(math.isfinite, vals))
            low, other, final, native, alternate, diff, absolute, thermal, p_err, e_err = vals
            assert rank == owner and 0 <= step < steps and 8 <= lev <= 13 and mask in (1, 2)
            assert 0 <= gained <= raw <= n and 0 <= lost <= alt <= n and 0 <= bad <= n
            assert alt == raw-gained+lost and max(p_err, e_err) <= 1e-10
            if n:
                assert (low <= 0) == bool(raw) and (other <= 0) == bool(alt) and (final <= 0) == bool(bad)
            assert absolute >= abs(diff)
            key = step, lev, rank, mask
            assert key not in entries
            entries[key] = (n, raw, alt, gained, lost, bad, *vals)
    rows = []
    for step in range(steps):
        levels = sorted({k[1] for k in entries if k[0] == step})
        assert levels in (list(range(8, 13)), list(range(8, 14)))
        volume = 0
        for lev in levels:
            for mask in (1, 2):
                group = [entries[step, lev, rank, mask] for rank in range(1, 9)]
                cols = list(zip(*group, strict=True))
                n, raw, alt, gained, lost, bad = map(sum, cols[:6])
                if not n:
                    continue
                volume += n*8.**(-lev)
                minima = [min(x[i] for x in group if x[0]) for i in range(6, 9)]
                native, alternate, diff, absolute, thermal = map(math.fsum, cols[9:14])
                rows.append(dict(step=step, level=lev, mask=mask == 2, leaves=n,
                                 nonpositive_transport=raw, nonpositive_alternate=alt,
                                 became_positive=gained, became_nonpositive=lost,
                                 nonpositive_committed=bad, minima=minima, native_work=native,
                                 alternate_work=alternate, change=diff, absolute_change=absolute,
                                 thermal=thermal, errors=[max(c) for c in cols[14:]]))
        assert volume == 1, (step, volume)
    return rows


def run():
    matched = load("epoch.json")
    ref = gate(load("reference.json"), matched, Path(sys.argv[2]))
    if sys.argv[1] == "gate":
        return
    assert sys.argv[1] == "measure"
    path = Path("trial/output_00001/data_00001.h5")
    with h5py.File(path) as f:
        h = f["header"].attrs
        a = h["aexp"].item()
        steps = h["nstep_coarse"].item()
        assert REFERENCE_STEPS < steps <= 128 and math.isclose(a, matched["aexp"], rel_tol=1e-12)
        assert h["levelmin"].item() == 8 and h["ncpu"].item() == 8
        assert h["omega_m"].item() > h["omega_b"].item() > 0
    logs = [Path(f"trial/rank_{i}.log").read_text() for i in range(8)]
    trial = measure("\n".join(logs), steps)
    check_start(trial, ref)
    assert math.isclose(a, trial["aexp"][-1], rel_tol=1e-12)
    assert all(math.isclose(x, y, rel_tol=1e-9)
               for x, y in zip(ref["aexp"], trial["aexp"][:REFERENCE_STEPS], strict=True))
    rows = budget(logs, steps)
    state = endpoint(path)
    counts = {k: sum(r[k] for r in rows) for k in ("nonpositive_transport", "nonpositive_alternate",
              "became_positive", "became_nonpositive", "nonpositive_committed")}
    assert sum(r["leaves"] for r in rows if r["mask"]) > 0
    # A clean final output cannot override even one recorded pre-cooling failure.
    failed = (counts["nonpositive_committed"] or trial["levels"] or trial["nonpositive_global_reports"]
              or state["nonpositive"] or any(re.search(r"\*\*\* DIAG rank=", t) for t in logs))
    status = "thermal_hold" if failed else "matched_thermal_checks_passed"
    result = dict(status=status, steps=steps, lcdm=state, qumond_aexp=matched["aexp"], summary=trial,
                  counts=counts, max_scaled_errors=[max(x["errors"][i] for x in rows) for i in range(2)],
                  masked_nonpositive=sum(r["nonpositive_committed"] for r in rows if r["mask"]),
                  scope="Single-update alternatives evaluated on native states, without trajectory feedback.")
    for name, obj in (("result", result), ("work", rows)):
        Path(name+".json").write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")
    print(status)


if __name__ == "__main__":
    run()
