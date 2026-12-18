"""Compare sampled copies of periodic inter-oct faces bit for bit."""
from collections import defaultdict
import json
import sys
from pathlib import Path

n = 256
stride = 10007
records = defaultdict(list)
for rank in range(8):
    for line in Path(f"rank_{rank}.log").read_text().splitlines():
        if not line.startswith("PEAK_FACE_ID "):
            continue
        fields = line.split()
        if len(fields) != 23:
            raise ValueError("Malformed sampled face")
        uid, side, writer = map(int, fields[1:4])
        if writer != rank + 1 or side not in (-1, 1):
            raise ValueError("Invalid face writer or side")
        if any(len(word) != 16 or any(c not in "0123456789ABCDEF" for c in word) for word in fields[4:]):
            raise ValueError("Invalid sampled floating-point words")
        records[uid].append((side, writer, tuple(fields[4:])))

expected = set()
periodic_expected = [0, 0, 0]
for uid in range(0, 3*n**3, stride):
    axis, cell = divmod(uid, n**3)
    coords = (cell % n, (cell // n) % n, cell // n**2)
    if coords[axis] % 2 == 0:
        expected.add(uid)
        periodic_expected[axis] += coords[axis] == 0


def validate(data):
    if set(data) != expected:
        raise ValueError("Missing or unexpected global face IDs")
    across_ranks = 0
    periodic = [0, 0, 0]
    for uid, copies in data.items():
        if len(copies) != 2 or {copy[0] for copy in copies} != {-1, 1}:
            raise ValueError(f"Face {uid} does not have two opposite copies")
        if copies[0][2] != copies[1][2]:
            raise ValueError(f"Face {uid} has different flux or limiter bits")
        across_ranks += copies[0][1] != copies[1][1]
        axis, cell = divmod(uid, n**3)
        coords = (cell % n, (cell // n) % n, cell // n**2)
        periodic[axis] += coords[axis] == 0
    if periodic != periodic_expected or not all(periodic) or not across_ranks:
        raise ValueError("Periodic or cross-rank faces are missing")
    return across_ranks, periodic


cross, periodic = validate(records)
# Verify that an omitted or corrupted recorded copy cannot pass the checker.
uid = next(iter(expected))
missing = dict(records)
missing[uid] = records[uid][:1]
try:
    validate(missing)
except ValueError:
    pass
else:
    raise AssertionError("Missing-copy control passed")
corrupt = dict(records)
side, writer, words = records[uid][0]
modified = ("0000000000000001" if words[0] != "0000000000000001" else "0000000000000000",) + words[1:]
corrupt[uid] = [(side, writer, modified), records[uid][1]]
try:
    validate(corrupt)
except ValueError:
    pass
else:
    raise AssertionError("Corrupted-copy control passed")
print(json.dumps({"sampled_faces": len(expected), "copies": sum(map(len, records.values())),
                  "cross_rank_faces": cross, "periodic_faces_by_axis": periodic,
                  "bitwise_equal_words_per_copy": 19, "sampling_stride": stride,
                  "negative_controls": "missing and modified copies rejected",
                  "scope": "Sampled inter-oct faces at the first fixed-grid step only."}, indent=2))
