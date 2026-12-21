"""Measure individual Poisson solves at a mesh change and the time of paired hydro updates."""
import csv
import hashlib
import json
from pathlib import Path
import re


def records(text, marker, count):
    return [list(map(float, tail.split(None, count)[:count])) for tail in text.split(marker)[1:]]


def timings(text):
    result = {}
    for match in re.finditer(r"Main step=\s*(\d+)(?:(?!Main step=).)*?Time elapsed since last coarse step:\s*([.\d]+) s", text, re.S):
        step = int(match[1])
        assert step not in result and float(match[2]) > 0
        result[step] = float(match[2])
    return result


def report_live():
    run = Path("live.txt").read_text().strip()
    forecast, = (r for r in json.loads(Path("forecast.json").read_text()) if r["run"] == run)
    with (Path("runs") / run / "rank_0.log").open("rb") as f:
        data = f.read(forecast["prefix_end"])
    assert hashlib.sha256(data).hexdigest() == forecast["prefix_sha256"]
    text = data.decode("latin1")
    pubs = records(text, "RAR_QUMOND_PUBLICATION_V1", 10)
    regrids = records(text, "RAR_QUMOND_MPI_REGRID_V1", 4)
    guess = records(text, "RAR_QUMOND_SECANT_GUESS_V1", 4)
    elapsed = timings(text)
    samples = []
    for step in range(245,253):
        rows = [r for r in pubs if r[0] == step]
        changes = [r for r in regrids if r[0] == step]
        flags = [r for r in guess if r[0] == step]
        assert len(changes) <= 1 and len(rows) == 2+len(changes) and len(flags) == len(rows)-1
        if changes:
            assert [rows[0][2],rows[1][2]] == changes[0][2:4]
        assert rows[-1][3:5] == [0,0] and all(r[1] == rows[0][1] for r in rows)
        for i,r in enumerate(rows):
            samples.append(dict(step=step, phase=("endpoint" if i==0 else "repeat" if i==len(rows)-1 else "remeshed"),
                                leaves=int(r[2]), newton_iterations=int(r[3]), qumond_iterations=int(r[4]),
                                newton_residual=r[5], qumond_residual=r[6],
                                newton_secant_ratio=flags[i][2] if i<len(flags) else None,
                                qumond_secant_ratio=flags[i][3] if i<len(flags) else None))
    with open("phases.csv","x",newline="") as stream:
        writer = csv.DictWriter(stream,samples[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(samples)
    assert max(max(r["newton_residual"], r["qumond_residual"]) for r in samples) <= 1e-9
    return {step:elapsed[step] for step in range(245,253)}


def compare():
    src = Path("control")
    summary = json.loads((src/"comparison.json").read_text())
    cold, warm = [timings((src/file).read_text()) for file in ("reference.log", "rank_0.log")]
    changed = summary["regrids"]
    assert changed == list(range(182,192))
    result = {}
    for label, steps in (("before", range(161,182)), ("remeshed", changed), ("all_after_restart_update", range(161,192))):
        c,w = (sum(data[i] for i in steps) for data in (cold,warm))
        result[label] = dict(steps=len(steps),cold_seconds=c,warm_seconds=w,ratio=w/c)
    return result


if __name__ == "__main__":
    print(json.dumps(dict(live_step_seconds=report_live(), paired_control=compare()), indent=2,allow_nan=False))
