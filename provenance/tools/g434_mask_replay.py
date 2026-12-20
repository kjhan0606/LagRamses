"""Replay the compiled Group 434 expansion marker across a virtual split."""
import csv
import itertools
import json
from pathlib import Path
import subprocess
import sys

audit = Path(sys.argv[1])
epoch = 280
samples, patches, events = {}, {}, {}
for rank in range(1, 17):
    for line in (audit / f"rank_{rank-1}.log").read_text().splitlines():
        if not line.startswith(("G434_SAMPLE_V1 ", "G434_CENTER_V1 ", "G434_PATCH_V1 ")):
            continue
        tag, step, *row = line.split()
        step = int(step)
        if step > epoch:
            continue
        key = step, rank
        if tag == "G434_CENTER_V1":
            assert int(row[0]) == rank and float(row[4]) > 1
            events.setdefault(key, []).append(tuple(map(int, row[1:4])))
        elif tag == "G434_SAMPLE_V1":
            assert int(row[0]) == rank and key not in samples
            samples[key] = tuple(map(int, row[2:]))
        else:
            assert row[:2] == ["12", str(rank)] and key not in patches
            patches[key] = tuple(map(int, row[2:]))
keys = set(itertools.product(range(276, epoch+1), range(1, 17)))
assert set(samples) == set(patches) == keys and events.keys() <= keys
centres = []
for step in range(276, epoch+1):
    for rank in range(1, 17):
        key = step, rank
        acquired = events.get(key, [])
        assert len(acquired) == samples[key][0]
        if step < epoch:
            centres.extend(acquired)
        else:
            assert not acquired
    assert all(samples[step, r][1] == len(centres) for r in range(1, 17))

with (audit / "centers_276.csv").open() as f:
    census = {tuple(int(r[k]) for k in "xyz") for r in csv.DictReader(f)}
assert len(centres) == len(census) == 18 and set(centres) == census
expected = {tuple((v+d) % 4096 for v, d in zip(c, delta))
            for c in census for delta in itertools.product(range(-2, 3), repeat=3)}
assert len(expected) == 322
assert [sum(patches[epoch, r][k] for r in range(1, 17)) for k in (0, 1)] == [322, 322]
lines = ["G434_CENTRES_V1", f"{epoch} {len(centres)}"] + [" ".join(map(str, c)) for c in centres]


def run(name, rows=None, reject=False):
    if rows is not None:
        Path(name).write_text("\n".join(rows) + "\n")
    result = subprocess.run(["./replay", name], capture_output=True, text=True)
    if reject:
        assert result.returncode > 0 and not result.stdout.strip(), name
        return
    result.check_returncode()
    header, *coords = [tuple(map(int, row.split())) for row in result.stdout.splitlines()]
    assert len(coords) == len(set(coords)) == header[1]
    return header, set(coords)


assert run("empty") == ((0, 0, 0, -1), set())
assert run("centres.txt", lines) == ((18, 322, 322, 0), expected)
bad = {"wrong_epoch": [lines[0], "279 18", *lines[2:]], "truncated": lines[:-1],
       "duplicate": lines[:-1]+[lines[2]], "outside": lines[:-1]+["4096 0 0"],
       "extra": lines+[lines[2]], "overflow": [lines[0], "280 129", *lines[2:]]}
for name, rows in bad.items():
    run(name, rows, reject=True)
print(json.dumps(dict(split_before=epoch, reconstructed_centres=len(centres),
                      without_history=0, restored=len(expected), symmetric_difference=0,
                      rejected=list(bad), scope="Local flag replay only, no HDF5 restart."), indent=2))
