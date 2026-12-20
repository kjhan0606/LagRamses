"""Audit the pressure-fix energy change on each owned leaf after set_uold."""
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g434_slope_pair import check_start, measure


def parse(logs):
    cells = {}
    for rank, log in enumerate(logs, 1):
        for line in log.splitlines():
            if "G434_DUAL_V1" not in line:
                continue
            fields = line.split()
            assert len(fields) == 18 and fields[0] == "G434_DUAL_V1"
            step, lev, owner, slot = map(int, fields[1:5])
            assert owner == rank and slot in (1, 2) and 8 <= lev <= 13 and 0 <= step < 8
            key = step, lev, owner, slot
            assert key not in cells
            n, bad, left, changed, positive, missed, loss = map(int, fields[5:12])
            mass, pre, post, diff, absolute, scale = map(float, fields[12:])
            assert all(map(math.isfinite, (mass, pre, post, diff, absolute, scale)))
            assert 0 <= min(bad, left, changed, positive, missed, loss)
            assert max(bad, left, changed) <= n and max(positive, loss) <= changed and missed <= bad
            assert mass >= 0 and absolute >= abs(diff) and scale >= abs(pre)
            assert abs(post-pre-diff) <= 1e-9*(scale+absolute)
            cells[key] = (n, bad, left, changed, positive, missed, loss, mass, pre, post, diff, absolute)
    rows = []
    for step in range(8):
        levels = sorted({k[1] for k in cells if k[0] == step})
        assert levels in (list(range(8, 13)), list(range(8, 14)))
        volume = 0
        for lev in levels:
            for slot in (1, 2):
                block = [cells[step, lev, rank, slot] for rank in range(1, 9)]
                n, bad, left, changed, positive, missed, loss, mass, pre, post, diff, absolute = map(sum, zip(*block))
                rows.append(dict(step=step, level=lev, mask=slot == 2, leaves=n, nonpositive_before=bad,
                                 nonpositive_after=left, changed=changed, positive_changed=positive,
                                 missed_negative=missed, decreased=loss, mass=mass, before=pre, after=post,
                                 signed_change=diff, absolute_change=absolute))
                volume += n*8.**(-lev)
        assert volume == 1, (step, volume)
    return rows


def summarize(rows):
    keys = ("leaves", "nonpositive_before", "nonpositive_after", "changed", "positive_changed",
            "missed_negative", "decreased", "signed_change", "absolute_change")
    result = {k: sum(x[k] for x in rows) for k in keys}
    last = sum(x["after"] for x in rows if x["step"] == 7)
    result["last_thermal"] = last
    result["sum_abs_over_last_thermal"] = result["absolute_change"]/last if last > 0 else None
    return result


if __name__ == "__main__":
    logs = [Path(f"trial/rank_{i}.log").read_text() for i in range(8)]
    ref = json.loads(Path("reference.json").read_text())["minmod"]
    trial = measure("\n".join(logs), 8)
    check_start(trial, ref)
    rows = parse(logs)
    total = summarize(rows)
    masked = summarize([x for x in rows if x["mask"]])
    assert masked["leaves"] > 0
    status = "no_detected_nonpositive_state_after_update"
    if trial["levels"] or trial["nonpositive_global_reports"] or total["nonpositive_after"]:
        status = "nonpositive_state_detected"
    elif total["changed"] == 0:
        status = "dual_update_not_exercised"
    print(json.dumps(dict(status=status, reference=ref, trial=trial, total=total, masked=masked,
                          rows=rows, scope="Leaf visits, code units before final gravity sync. "
                          "Counts can include the same cell on successive steps."),
                     indent=2, allow_nan=False))
