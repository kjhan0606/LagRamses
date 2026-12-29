"""Replay Hilbert ownership on G451 gas meshes. No solver or timing estimate."""
import json
import re
from pathlib import Path

import h5py
import numpy as np

RANKS = 16
BITS = 21
SPAN = 1 << (3*BITS)
SAVED = [i*(SPAN//RANKS) for i in range(1, RANKS)]
src = Path("hilbert.f90").read_text().lower().split("subroutine hilbert3d(", 1)[1]
table = re.split(r"state_diagram\s*=\s*reshape\s*\(\s*\(/", src)[1].split("/)", 1)[0]
FSM = np.array(re.findall(r"\d+", table), dtype=np.uint8).reshape(12, 2, 8)
assert np.all(np.sort(FSM[:, 1]) == np.arange(8))


def hilbert(mesh, level, sl):
    """Oct centres in a unit periodic box, as in cmp_ordering."""
    xyz = []
    for axis in (1, 2, 3):
        raw = mesh[f"xg_{axis}"][sl]*(1 << level)
        coord = np.rint(raw).astype(np.int32)
        assert np.array_equal(raw, coord) and np.all(coord % 2 == 1)
        assert np.all((coord > 0) & (coord < 1 << level))
        xyz.append(coord)
    x, y, z = xyz
    state = np.zeros(len(x), dtype=np.uint8)
    key = np.zeros(len(x), dtype=np.int64)
    for bit in range(BITS-1, -1, -1):
        shift = bit-(BITS-level)
        digit = (4*((x >> shift) & 1) + 2*((y >> shift) & 1) +
                 ((z >> shift) & 1)) if shift >= 0 else 0
        key *= 8
        key += FSM[state, 1, digit]
        state = FSM[state, 0, digit]
    return key


def read_mesh(path):
    fields = {}
    for line in path.with_name(path.name.replace("data_", "info_").replace(".h5", ".txt")).read_text().splitlines():
        k, _, val = line.partition("=")
        fields[k.strip()] = val.strip()
    assert [int(fields[k]) for k in ("ncpu", "ndim", "levelmin", "levelmax")] == [16, 3, 8, 20]
    assert float(fields["boxlen"]) == 1
    levels = {}
    with h5py.File(path, "r") as f:
        for suffix in ("", "_middle", "_low"):
            expected = [0, *SAVED, SPAN] if not suffix else [0]*17
            np.testing.assert_array_equal(f["domain/bound_key"+suffix][:], expected)
        for level in range(1, BITS):
            name = f"amr/level_{level}"
            if name not in f:
                continue
            mesh = f[name]
            counts = mesh["ngrid_per_cpu"][:].astype(np.int64)
            assert counts.shape == (16,) and np.all(counts >= 0)
            n = int(counts.sum())
            if not n:
                continue
            assert mesh["xg_1"].size == n and mesh["son_flag"].size == 8*n
            keys = np.empty(n, dtype=np.int64)
            leaves = np.empty(n, dtype=np.uint8)
            for i in range(0, n, 262144):
                end = min(n, i+262144)
                keys[i:end] = hilbert(mesh, level, slice(i, end))
                flags = mesh["son_flag"][8*i:8*end].reshape(-1, 8)
                leaves[i:end] = (flags == 0).sum(axis=1)
            owners = np.searchsorted(SAVED, keys, side="right")
            np.testing.assert_array_equal(owners, np.repeat(np.arange(16), counts))
            levels[level] = keys, leaves
            print(path.name, level, n, "owners verified", flush=True)
    assert set(range(8, 13)) <= set(levels)
    for level, (keys, leaves) in levels.items():
        assert 8*len(keys) - int(leaves.sum()) == len(levels.get(level+1, ([],))[0])
    return 1/float(fields["aexp"])-1, levels


def cuts(levels, bits):
    """Interpolate within bins like hilbert_bounds_from_hist. Round cuts up
    to the first integer key assigned to the next domain."""
    bins = 1 << bits
    hist = np.zeros(bins, dtype=np.int64)
    for keys, _ in levels.values():
        hist += np.bincount(keys >> (63-bits), minlength=bins)
    cdf = hist.cumsum()
    total = int(cdf[-1])
    result = []
    for rank in range(1, RANKS):
        target = rank*total
        i = int(np.searchsorted(cdf, (target+RANKS-1)//RANKS))
        num = target - (int(cdf[i-1])*RANKS if i else 0)
        den = int(hist[i])*RANKS
        assert 0 < num <= den
        width = SPAN//bins
        result.append(i*width + (num*width + den-1)//den)
    assert all(a < b for a, b in zip([0]+result, result+[SPAN]))
    return result


def evaluate(levels, bounds):
    counts, leaves = {}, {}
    for level, (keys, weights) in levels.items():
        owners = np.searchsorted(bounds, keys, side="right")
        counts[level] = np.bincount(owners, minlength=16)
        leaves[level] = np.bincount(owners, weights, minlength=16).astype(np.int64)
        assert counts[level].sum() == len(keys) and leaves[level].sum() == weights.sum()

    def stats(x):
        return dict(per_rank=x.tolist(), peak_to_mean=float(x.max()/x.mean()))

    active = [counts[l] for l in counts if l >= 8]
    # nsubcycle=1. Only an equal-cost, per-level barrier proxy.
    barrier = sum(int(x.max()) for x in active)
    return dict(octs=stats(sum(counts.values())), leaves=stats(sum(leaves.values())),
                refined=stats(sum(v for l, v in counts.items() if l > 8)),
                per_level={l: stats(x) for l, x in counts.items()},
                sum_level_maxima=barrier,
                barrier_ratio=barrier*16/int(sum(active).sum()))


def main():
    a, b = map(Path, Path("snapshots.txt").read_text().splitlines())
    z1, first = read_mesh(a)
    z2, last = read_mesh(b)
    assert 58 < z1 < 59 and 48 < z2 < 49
    baseline = evaluate(first, SAVED)["octs"]["per_rank"]
    assert (sum(baseline), min(baseline), max(baseline)) == (6928501, 149796, 1149510)
    proposed = {"saved": SAVED}
    for bits in (16, 19, 22):
        proposed[f"hist{bits}"] = cuts(first, bits)
    results = dict(redshifts=[z1, z2], trials={})
    for label, bounds in proposed.items():
        trial = dict(cuts=bounds, first=evaluate(first, bounds), later=evaluate(last, bounds))
        results["trials"][label] = trial
        for epoch in ("first", "later"):
            x = trial[epoch]
            print(label, epoch, *(round(x[k]["peak_to_mean"], 5) for k in ("octs","leaves","refined")),
                  round(x["barrier_ratio"], 5), flush=True)
    Path("summary.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
