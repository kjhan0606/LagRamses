"""Locate negative thermal energies relative to MPI and refinement boundaries."""
import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np


def measure(folder):
    cells = {}
    kicks = {}
    for rank in (1, 2):
        leaves = np.loadtxt(folder / f"composite_epoch_00051_rank{rank:05d}_leaf.tsv")
        for leaf in leaves:
            level = int(leaf[1])
            pos = tuple(np.floor(leaf[2:5] * 2**level).astype(int))
            key = (level, pos)
            assert key not in cells
            cells[key] = (rank, int(leaf[0]), leaf)
        rows = np.loadtxt(folder / f"gravity_kicks_00025_rank{rank:05d}.tsv")
        for row in rows[(rows[:, 0] == 0) & (rows[:, 2] == 6)]:
            key = (rank, int(row[1]))
            assert key not in kicks
            kicks[key] = row

    levels = [level for level, _ in cells]
    assert max(levels) == 6 and sum(2.**(-3*l) for l in levels) == 1.
    finest = {pos: entry for (level, pos), entry in cells.items() if level == 6}
    assert set(kicks) == {(rank, idx) for rank, idx, leaf in finest.values()}
    counts = Counter()
    failures = []
    for pos, (rank, idx, leaf) in sorted(finest.items()):
        row = kicks[rank, idx]
        np.testing.assert_allclose(row[3], leaf[6], rtol=1.e-12, atol=0)
        np.testing.assert_allclose(row[6:9], leaf[10:13], rtol=1.e-12, atol=0)
        energy = row[12] - np.dot(row[9:12], row[9:12]) / (2*row[4])
        coarse_faces, mpi_faces = [], []
        for axis in range(3):
            for sign in (-1, 1):
                adjacent = np.array(pos)
                adjacent[axis] = (adjacent[axis] + sign) % 64
                for level in range(6, min(levels)-1, -1):
                    key = level, tuple(adjacent // 2**(6-level))
                    if key in cells:
                        break
                else:
                    raise ValueError("Missing face neighbour")
                face = "xyz"[axis] + ("+" if sign == 1 else "-")
                if level < 6:
                    coarse_faces.append(face)
                if cells[key][0] != rank:
                    mpi_faces.append(face)
        group = (len(coarse_faces), len(mpi_faces), bool(energy < 0))
        counts[group] += 1
        if energy < 0:
            failures.append(dict(rank=rank, cell=idx, center=leaf[2:5].tolist(),
                                 internal_energy=energy, coarse_faces=coarse_faces, mpi_faces=mpi_faces))
    return dict(update=26, level=6, cells=len(finest), failures=failures,
                counts=[dict(coarse_faces=c, mpi_faces=m, negative=b, cells=n)
                        for (c,m,b),n in sorted(counts.items())])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    print(json.dumps(measure(parser.parse_args().folder), indent=2, allow_nan=False))
