"""Measure saved versus continuous evolution through the same four transports."""
import itertools
import json
from pathlib import Path
import re
import sys

import numpy as np

sys.path.insert(0, str(Path.cwd()))
from check import close, inventory, records
from g434_qwork import parse

steps = range(280, 284)
target = (1920, 2036, 1914)


def read_run(root, resumed):
    summary = json.loads((root / "summary.json").read_text())
    log = (root / "rank_0.log").read_text()
    assert summary["final_coarse_step"] == 284
    assert summary["completed_steps"] == (4 if resumed else 8)
    assert len(summary["regrids"]) == summary["completed_steps"]
    assert len(summary["rms_force"]) == 3*summary["completed_steps"] + 1
    assert "RAR_QUMOND_REGRID_GUESS_V1" not in log
    assert "RAR_QUMOND_FFT_PRECOND_V1" in log and "AGN checkpoint ledger restored" in log
    assert set(re.findall(r"RAR_COMPOSITE_MODEL_V1\s+([TF])", log)) == {"T"}
    if resumed:
        ref = json.loads((root / "reference.json").read_text())
        clock, = records(log, "RAR_QUMOND_RESTART_CLOCK_V1", 3)
        close(clock, [280, ref["final_time"], ref["proper_time"]])
        assert ref["final_coarse_step"] == 280 and ref["index"] == 7
    ends = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)[-4:]
    close(ends[:, 0], list(steps))
    close(ends[:, 3], [.085]*4)
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)[-13:]
    # The split field labels the same instant by the next transport index.
    assert fields[0, 0] == (280 if resumed else 279)
    close(fields[1:, 0], np.repeat(list(steps), 3))
    close(fields[:, 1], np.r_[ends[0, 1], np.repeat(ends[:, 2], 3)])
    assert np.isfinite(fields).all() and np.all(fields[:, -1] > 0)
    birth = inventory(log, "after_native_birth")[-4:]
    close(birth[:, 0], list(steps))
    assert np.isfinite(birth).all()
    assert not birth[:, [24, 32]].any()
    close(birth[:, 3], [summary["gas_mass"]]*4, rtol=1.e-9)
    cooling, cells, flags, samples, counts = {}, {}, {}, {}, {}
    for line in log.splitlines():
        if "[RAR_COOLING_LEVEL]" not in line:
            continue
        row = {k: float(v) for k, v in re.findall(r"(\w+)=\s*(\S+)", line)}
        step, lev = int(row["step"]), int(row["level"])
        if step in steps:
            assert np.isfinite(list(row.values())).all() and row["nonfinite_cells"] == 0
            assert (step, lev) not in cooling
            close(row["time_code"], ends[step-280, 2])
            cooling[step, lev] = row["leaf_updates"]
    assert set(cooling) == set(itertools.product(steps, range(8, 14)))
    for rank in range(1, 17):
        text = (root / f"rank_{rank-1}.log").read_text()
        restore = re.findall(r"^G434_RESTORE_V1 (.*)$", text, re.M)
        assert restore == ([f"280 {rank} 18"] if resumed else [])
        gen = re.findall(r"RAR_QUMOND_SOURCE_GENERATION_V1\s+(\d+)\s+(\S+)\s+(\d+)", text)
        updates = [(int(i), float(t), int(k)) for i, t, k in gen if i != k and int(i) in steps]
        close(updates, [[int(i), t, int(i)+1] for i, _, t, _, _ in ends])
        for line in text.splitlines():
            if not line.startswith("G434_"):
                continue
            tag, step, *row = line.split()
            step = int(step)
            if step not in steps:
                continue
            key = step, rank
            if tag == "G434_SAMPLE_V1":
                who, tested, new, total = map(int, row)
                assert who == rank and new == 0 and total == 18 and key not in samples
                samples[key] = tested
            elif tag == "G434_CENTER_V1":
                raise ValueError("New centre selected after the split")
            elif tag == "G434_PATCH_V1":
                lev, who, hits, added, previous = map(int, row)
                assert lev == 12 and who == rank and key not in flags
                flags[key] = hits, added, previous
            elif tag == "G434_QWORK_V1":
                q = parse(line)
                k = step, rank, q["level"]
                assert not any(q["bad"]) and q["rank"] == rank and k not in counts
                assert abs(q["dt"]-.085) < 1.e-12
                counts[k] = q["leaves"]
            elif tag == "G434_CELL_V1":
                lev, who, x, y, z = map(int, row[:5])
                k = step, x, y, z
                assert k not in cells and lev == 13 and who == rank
                assert (x//2, y//2, z//2) == target and len(row) == 16
                cells[k] = list(map(float, row[5:]))
    assert len(cells) == 32 and np.isfinite(list(cells.values())).all()
    assert set(samples) == set(flags) == set(itertools.product(steps, range(1, 17)))
    for step, grid in zip(steps, summary["regrids"][-4:]):
        assert grid[0] == step
        assert [sum(flags[step, r][k] for r in range(1, 17)) for k in (0, 1)] == [322, 322]
        assert sum(v for k, v in counts.items() if k[0] == step) == grid[2]
        assert sum(cooling[step, lev] for lev in range(8, 14)) == grid[3] == birth[step-280, 21]
    return dict(fields=fields, birth=birth, ends=ends, cells=cells, flags=flags, samples=samples,
                counts=counts, cooling=cooling, grids=summary["regrids"][-4:])


def fraction(a, b):
    assert np.isfinite(a).all() and np.isfinite(b).all() and min(a) > 0 and min(b) > 0
    return float(np.max(np.abs(b/a-1)))


def thermal(u):
    return u[:, 4] - .5*(u[:, 1:4]**2).sum(axis=1)/u[:, 0]


def compare(a, b):
    for k in ("flags", "samples", "counts", "cooling", "grids"):
        assert a[k] == b[k], k
    close(a["ends"], b["ends"])
    close(a["fields"][:, 1:3], b["fields"][:, 1:3])
    close(a["birth"][:, :3], b["birth"][:, :3])
    assert a["cells"].keys() == b["cells"].keys()
    rows = []
    for step in steps:
        keys = sorted(k for k in a["cells"] if k[0] == step)
        x, y = [np.array([run["cells"][k] for k in keys]) for run in (a, b)]
        assert x.shape == y.shape == (8, 11)
        close(x[:, 0], y[:, 0])
        row = dict(step=step)
        for name, start in (("input", 1), ("transported", 6)):
            p, q = x[:, start:start+5], y[:, start:start+5]
            row[name] = dict(rho_max_fraction=fraction(p[:, 0], q[:, 0]),
                             thermal_max_fraction=fraction(thermal(p), thermal(q)),
                             momentum_max_absolute=float(np.max(abs(p[:, 1:4]-q[:, 1:4]))))
        rows.append(row)
    return dict(force_rms_max_fraction=fraction(a["fields"][:, -1], b["fields"][:, -1]),
                mass_max_fraction=fraction(a["birth"][:, 3], b["birth"][:, 3]),
                energy_max_fraction=fraction(a["birth"][:, 7], b["birth"][:, 7]), steps=rows,
                scope="Four diagnostic steps. Local gas samples and global norms only.")


if __name__ == "__main__":
    control = read_run(Path(sys.argv[1]), False)
    trial = read_run(Path.cwd(), True)
    print(json.dumps(compare(control, trial), indent=2, allow_nan=False))
