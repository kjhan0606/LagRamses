"""Infer a conservative cross-node face count without guessing rank placement."""
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path

root = Path(__file__).resolve().parent
allocation = dict(line.split("=", 1) for line in (root / "allocation.txt").read_text().splitlines())
if allocation["node_count"] != "3":
    raise ValueError("The inference requires three allocated nodes")
rows = [line.split("|") for line in (root / "step_accounting.tsv").read_text().splitlines()]
steps = [row for row in rows if row[0] == "1780572.0"]
if len(steps) != 1 or steps[0][1:3] != ["COMPLETED", "8"] or steps[0][3] != allocation["nodes"]:
    raise ValueError("MPI step does not cover the recorded allocation")
summary = json.loads((root / "faces.json").read_text())
faces = defaultdict(list)
for rank in range(8):
    with (root / f"rank_{rank}.log").open() as stream:
        for line in stream:
            if line.startswith("PEAK_FACE_ID "):
                row = line.split()
                if len(row) != 23 or int(row[3]) != rank + 1:
                    raise ValueError("Malformed sampled face record")
                faces[int(row[1])].append((int(row[2]), rank, tuple(row[4:])))
if len(faces) != summary["sampled_faces"]:
    raise ValueError("Mismatch in unique sampled faces")
edges = Counter()
for uid, copies in faces.items():
    if len(copies) != 2 or {item[0] for item in copies} != {-1, 1} or copies[0][2] != copies[1][2]:
        raise ValueError(f"Face {uid} failed pairwise identity")
    left, right = copies[0][1], copies[1][1]
    if left != right:
        edges[tuple(sorted((left, right)))] += 1
if sum(edges.values()) != summary["cross_rank_faces"]:
    raise ValueError("Mismatch in cross-rank face count")
# Every actual assignment of eight ranks to three used nodes appears in
# this exhaustive set. Labels need not match the actual host ordering.
cut_counts = [sum(weight for (left, right), weight in edges.items() if groups[left] != groups[right])
              for groups in product(range(3), repeat=8) if len(set(groups)) == 3]
if not cut_counts or min(cut_counts) < 1:
    raise ValueError("The sample does not prove a cross-node face")
print(json.dumps({"job": 1780572, "sampled_faces": len(faces),
                  "cross_rank_faces": sum(edges.values()), "nodes": allocation["nodes"],
                  "minimum_cross_node_faces": min(cut_counts),
                  "maximum_cross_node_faces": max(cut_counts),
                  "rank_pair_counts": {f"{a}-{b}": count for (a, b), count in sorted(edges.items())},
                  "assumption": "All three nodes in the eight-task MPI step run at least one task.",
                  "scope": "First fixed-grid step and sampled faces only."}, indent=2))
