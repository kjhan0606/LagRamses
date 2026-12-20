"""Check archived Group 434 baryon-only MPI logs up to the matched expansion."""
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import sys

base = Path(sys.argv[1])
previous = None
scale = .01
reports = []
assert sys.argv[2:] in ([], ["--newton"])
mond = not sys.argv[2:]
segments = ((1764143, 0, 4), (1764313, 4, 8), (1764616, 8, 24), (1765622, 24, 72),
            (1765639, 72, 195)) if mond else ((1765503, 0, 24), (1766352, 24, 72), (1774968, 72, 195))
for index, (job, start, end) in enumerate(segments):
    path = base/f"qumond_g434_sources_{job}"
    if previous:
        parent = previous/"checkpoint.sha256"
        digest = hashlib.sha256(parent.read_bytes()).hexdigest()
        assert f"{digest}  {parent}" in (path/"parents.sha256").read_text().splitlines()
    nml = (path/"effective.nml").read_text()
    for field, value in (("nrestart", str(index)), ("slope_type", "2"), ("pressure_fix", ".false."),
                         ("riemann", "'hllc'"), ("use_mond", ".true." if mond else ".false.")):
        assert re.search(rf"^\s*{field}\s*=\s*{re.escape(value)}\s*$", nml, re.M | re.I)
    info = json.loads((path/"summary.json").read_text())
    assert info["stars"] == info["sinks"] == 0 and not info["regrids"]
    assert info["completed_steps"] == end-start and info["initial_scale_factor"] == scale
    assert info["timesteps"] == [.085]*(end-start)
    assert info["leaves"] == info["final_leaves"] == 72006460
    scale = info["final_scale_factor"]
    errors = []
    for rank in range(16):
        text = (path/f"rank_{rank}.log").read_text()
        assert text.strip()
        for line in text.splitlines():
            if re.search(r"\*\*\* DIAG rank=|neg_cells=\s*(?:[1-9]|\*)|godunov\+sync lev=|"
                         r"failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:|"
                         r"Too many iterations in solve_cooling|ERROR in solve_cooling", line, re.I):
                errors.append([rank, line.strip()])
        if rank:
            continue
        assert "Run completed" in text
        steps = [int(v) for v in re.findall(r"Fine step=\s*(\d+)", text)]
        assert steps == list(range(start, end+1))
        entries = re.findall(r"RAR_GLOBAL_INVENTORY_V2after_cooling\s+(\d+)\s+\S+\s+(\S+)\s+(\d+)\s+18\s", text)
        visits = Counter((int(step), int(level)) for step, a, level in entries)
        expected = Counter((s, lev) for s in range(start, end) for lev in range(8,14))
        assert visits == expected, (job, visits-expected, expected-visits)
        last_a = float(entries[-1][1])
        assert math.isclose(last_a, scale, rel_tol=1e-12)
        mins = list(map(float, re.findall(r"DIAG create_sink: eint_min=\s*(\S+)", text)))
        assert mins and min(mins) > 0
    reports.append(dict(job=job, start=start, end=end, scale=scale, ranks=16, after_cooling_entries=len(entries),
                        min_create_sink=min(mins), alerts=len(errors), sample=errors[:3]))
    previous = path
assert math.isclose(scale, .015019007540725183, rel_tol=1e-12)
assert sum(x["after_cooling_entries"] for x in reports) == 195*6
Path("history.json").write_text(json.dumps(reports, indent=2, allow_nan=False)+"\n")
assert not any(x["alerts"] for x in reports), "Recorded errors. Hold comparison."
