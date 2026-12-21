"""Forecast the next output from complete, sequential updates in a live RAMSES log."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
from statistics import median

CLOCK = re.compile(rb"Total running time:\s*([.\d]+)\s*s\s*\n")
STEP = re.compile(rb"Main step=\s*(\d+)")
WALL = re.compile(rb"Time elapsed since last coarse step:\s*([.\d]+) s")
PUBLICATION = re.compile(rb"RAR_QUMOND_PUBLICATION_V1\s+(\d+)\s+\S+\s+(\d+)\s+(\d+)\s+(\d+)")

def inventory(block, stage, step):
    pat = rb"RAR_GLOBAL_INVENTORY_V1\s*" + stage + rb"\s+(\d+)\s+(\S+)"
    hit, = re.findall(pat, block)
    assert int(hit[0]) == step
    return float(hit[1])


def measure(path, clock):
    with (path/"rank_0.log").open("rb") as stream:
        log = stream.read()
    q = "_l_" not in path.name
    stage = b"after_native_birth" if q else b"after_cooling"
    rows = []
    offset = 0
    for match in CLOCK.finditer(log):
        block = log[offset:match.start()]
        offset = match.end()
        steps = STEP.findall(block)
        if not rows and not q and not steps:
            # On restart LCDM prints the mesh step before the first mass-conservation report.
            steps = re.findall(rb"Fine step=\s*(\d+)", block)
        token, = steps
        step = int(token)
        seconds, = WALL.findall(block)
        a = inventory(block, stage, step)
        pubs = PUBLICATION.findall(block)
        assert all(int(p[0]) == step for p in pubs) and bool(pubs) == q
        iters = sum(int(p[2])+int(p[3]) for p in pubs)
        run_s = float(match[1])
        if rows:
            prev = rows[-1]
            assert step == prev["step"]+1 and a > prev["a"] and run_s > prev["run_s"]
        rows.append(dict(step=step, a=a, run_s=run_s, seconds=float(seconds),
                         iterations=iters, leaves=int(pubs[-1][1]) if q else None))
    assert len(rows) >= 18 and offset > 0
    namelist = (path/"effective.nml").read_text()
    def param(name):
        return re.search(rf"(?im)^\s*{name}\s*=\s*([^\s!]+)", namelist)[1]
    assert int(param("ncontrol")) == 1 and int(param("nrestart")) == 2
    target = int(param("foutput")) if q else float(param("aout"))
    last = rows[-1]
    horizon = {}
    for n in (4, 12):
        # Includes communication and other overhead between the native timing records.
        before = rows[-n-1:-1]
        recent = rows[-n:]
        dt = [(b["run_s"]-a["run_s"]) for a,b in zip(before,recent)]
        da = [(b["a"]-a["a"]) for a,b in zip(before,recent)]
        left = target-last["step"]-1 if q else math.ceil((target-last["a"])/median(da))
        assert left > 0
        horizon[str(n)] = dict(median_seconds=median(dt), steps_to_output=left,
                               hours_to_output=left*median(dt)/3600,
                               median_iterations=median(r["iterations"] for r in recent) if q else None)
    saved = path/"output_00002/info_00002.txt"
    def header(field):
        return float(re.search(rf"(?im)^\s*{field}\s*=\s*(\S+)", saved.read_text())[1])
    assert saved.is_file() and (saved.parent/"COMPLETE").is_file()
    return dict(run=path.name, prefix_end=offset, prefix_sha256=hashlib.sha256(log[:offset]).hexdigest(),
                restart_info=str(saved.resolve()), restart_a=header("aexp"),
                target_step=target if q else None, target_a=None if q else target,
                last_complete=last, elapsed_at_scheduler_check_s=int(clock["ElapsedRaw"]),
                wall_limit_minutes=int(clock["TimelimitRaw"]), horizon=horizon), rows


if __name__ == "__main__":
    with open("accounting.txt") as f:
        clocks = {r["JobIDRaw"]: r for r in csv.DictReader(f, delimiter="|")}
    out = []
    for line in Path("runs.txt").read_text().splitlines():
        path = Path(line)
        clock = clocks[path.name.rsplit("_", 1)[1]]
        assert clock["State"] == "RUNNING"
        result, rows = measure(path, clock)
        out.append(result)
        with open(path.name+".csv", "x", newline="") as f:
            writer = csv.DictWriter(f, rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    print(json.dumps(out, indent=2, allow_nan=False))
