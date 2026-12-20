"""Check exact coverage of the target volume through a single extra AMR level."""
import csv
import itertools
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
from check import records
from g434_qwork import parse

target = (1920, 2036, 1914)
steps = range(276, 280)


def describe(states):
    def internal(u):
        assert min(u[:, 0]) > 0
        return u[:, 4] - .5 * (u[:, 1:4]**2).sum(axis=1) / u[:, 0]

    thermal = internal(states)
    assert min(thermal) > 0
    mean = states.mean(axis=0)
    # Restrict conserved variables before subtracting the bulk kinetic energy.
    bulk = internal(mean[None, :])[0]
    variance = .5 * np.mean(states[:, 0] * np.sum(
        (states[:, 1:4] / states[:, :1] - mean[1:4] / mean[0])**2, axis=1))
    np.testing.assert_allclose(bulk, thermal.mean()+variance, rtol=1e-9, atol=1e-14*abs(mean[4]))
    return dict(conserved_mean=mean.tolist(), thermal_mean=thermal.mean(),
                thermal_min=thermal.min(), restricted_internal=bulk, unresolved_kinetic=variance)


def expansion_coverage(samples, points):
    assert sorted(samples) == list(itertools.product(steps, range(1, 17)))
    centers, buffer, report = set(), set(), {}
    for step in steps:
        valid = 0
        before = len(centers)
        for rank in range(1, 17):
            tested, selected, total = samples[step, rank]
            observed = points.get((step, rank), {})
            assert len(observed) == selected <= tested
            valid += tested
            for xyz in observed:
                assert xyz not in centers
                centers.add(xyz)
                for delta in itertools.product(range(-2, 3), repeat=3):
                    buffer.add(tuple((p+d) % 4096 for p, d in zip(xyz, delta)))
        assert all(samples[step, rank][2] == len(centers) for rank in range(1, 17))
        if step == 276:
            assert valid == 54151489 and len(centers) == 18 and len(buffer) == 322
            first = {p: s for (t, _), entries in points.items() if t == step for p, s in entries.items()}
            with open("centers_276.csv") as f:
                expected = {tuple(int(row[k]) for k in "xyz"): float(row["score"]) for row in csv.DictReader(f)}
            assert set(first) == set(expected) and max(first, key=first.get) == target
            for xyz, score in expected.items():
                np.testing.assert_allclose(first[xyz], score, rtol=1e-9, atol=0)
            np.testing.assert_allclose(first[target], 10.618685441356572, rtol=1e-9, atol=0)
        report[step] = dict(complete=valid, new=len(centers)-before, centers=len(centers),
                            requested=len(buffer))
    return report



def mesh_census(text, summary, cooling):
    """Compare grid counts at each reported fine step to the per-level cooling ledger."""
    import re
    grids = {}
    current = {}
    for line in text.splitlines():
        if line.strip() in ("Initial mesh structure", "Mesh structure"):
            current = {}
        row = re.match(r"\s*Level\s+(\d+) has\s+(\d+) grids", line)
        if row:
            lev, count = map(int, row.groups())
            assert lev not in current
            current[lev] = count
        row = re.match(r"\s*Fine step=\s*(\d+)", line)
        if row:
            step = int(row.group(1))
            assert step not in grids and current[8] == 256**3//8
            assert set(current) in (set(range(1, 13)), set(range(1, 14)))
            # The complete base tree is printed too. Levels below 8 have no leaves.
            assert all(current[k+1] == 8*current[k] for k in range(1, 8))
            grids[step] = {k: n for k, n in current.items() if k >= 8}
    assert sorted(grids) == list(range(276, summary["final_coarse_step"]+1))
    for step, _, initial, final in summary["regrids"]:
        step = int(step)
        before, after = grids[step], grids[step+1]
        assert initial == 256**3 + 7*sum(n for k,n in before.items() if k > 8)
        assert final == 256**3 + 7*sum(n for k,n in after.items() if k > 8)
        counts = cooling[str(step)]
        assert set(map(int, counts)) == set(after)
        for lev, count in after.items():
            # Each grid covers eight cells. Each finer grid replaces one leaf.
            assert 8*count-after.get(lev+1, 0) == counts[str(lev)]["leaf_updates"]
    return grids


def first_refinement(text, summary, prior, cooling, marked):
    old = mesh_census(Path("minmod.log").read_text(), prior,
                      json.loads(Path("minmod_recovery.json").read_text())["cooling"])
    new = mesh_census(text, summary, cooling)
    assert old[276] == new[276] and not new[276].get(13, 0)
    delta = {k: new[277].get(k, 0)-old[277].get(k, 0) for k in range(8, 14)}
    assert not old[277].get(13, 0) and delta[13] == marked and delta[8] == 0
    assert all(n >= 0 for n in delta.values())
    extra = sum(delta[k] for k in range(9, 13))
    change = summary["regrids"][0][3]-prior["regrids"][0][3]
    assert change == 7*(marked+extra)
    return dict(grid_difference=delta, direct_leaf_excess=7*marked,
                lower_level_leaf_excess=7*extra, total_leaf_excess=int(change),
                scope="Level counts only. The locations of the extra coarser grids are unknown.")

def main():
    mode = sys.argv[1] if len(sys.argv) == 2 else "patch"
    global steps
    assert mode in ("patch", "patchmc", "expansion")
    adaptive = mode == "expansion"
    steps = range(276, 284 if adaptive else 280)
    samples, points = {}, {}
    method = "HLLC2" if mode == "patchmc" else "HLLC1"
    flags, stages, cells = {}, {}, {i: {} for i in steps}
    for rank in range(1, 17):
        for line in Path(f"rank_{rank-1}.log").read_text().splitlines():
            if line.startswith("G434_QWORK_V1"):
                row = parse(line)
                key = (row["step"], row["level"], rank)
                assert key not in stages and row["rank"] == rank and not any(row["bad"])
                assert row["step"] in steps and abs(row["dt"] - .085) < 1e-12
                stages[key] = row
            elif line.startswith("G434_SAMPLE_V1"):
                step, owner, tested, selected, total = map(int, line.split()[1:])
                assert adaptive and step in steps and owner == rank and (step, rank) not in samples
                samples[step, rank] = tested, selected, total
            elif line.startswith("G434_CENTER_V1"):
                fields = line.split()
                step, owner, x, y, z = map(int, fields[1:6])
                assert adaptive and step in steps and owner == rank and len(fields) == 7
                score = float(fields[6])
                assert np.isfinite(score) and score > 1 and 0 <= min(x,y,z) <= max(x,y,z) < 4096
                row = points.setdefault((step, rank), {})
                assert (x, y, z) not in row
                row[x, y, z] = score
            elif line.startswith("G434_PATCH_V1"):
                step, lev, owner, hits, added, prev = map(int, line.split()[1:])
                assert lev == 12 and owner == rank and 0 <= added <= hits <= (16000 if adaptive else 125)
                assert prev in (-1, 0, 1) and (step, rank) not in flags
                flags[step, rank] = hits, added, prev
            elif line.startswith("G434_CELL_V1"):
                words = line.split()
                step, lev, owner, x, y, z = map(int, words[1:7])
                assert len(words) == 18 and owner == rank and lev == (12 if step == 276 else 13)
                values = np.asarray(words[7:], float)
                assert np.isfinite(values).all() and .018 < values[0] < .020
                assert (x, y, z) not in cells[step]
                cells[step][x, y, z] = values
    assert sorted(flags) == list(itertools.product(steps, range(1, 17)))
    selection = expansion_coverage(samples, points) if adaptive else {}
    result = json.loads(Path("summary.json").read_text())
    prior = json.loads(Path("minmod.json").read_text())
    # The original MC run stopped during 279. Use its actual first regrid.
    # Minmod supplies a common endpoint clock and mass, not an MC end state.
    if mode == "patchmc":
        first = json.loads(Path("epochs.json").read_text())["original"][0]
        assert first["update"] == 276
        baseline = first["leaves"]
    else:
        baseline = prior["regrids"][0][3]
    cooling = json.loads(Path("recovery.json").read_text())["cooling"]
    log = Path("rank_0.log").read_text()
    assert "Run completed" in log and result["final_coarse_step"] == steps.stop
    if adaptive:
        assert result["final_time"] > prior["final_time"]
        assert result["final_scale_factor"] > prior["final_scale_factor"]
    for key in (("gas_mass",) if adaptive else ("final_time", "final_scale_factor", "gas_mass")):
        np.testing.assert_allclose(result[key], prior[key], atol=0, rtol=1e-10)
    begins = records(log, "RAR_QUMOND_EVOLVE_BEGIN_V1", 5)
    ends = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    np.testing.assert_array_equal(ends[:, 0], list(steps))
    if len(begins) == len(ends)+1:
        last = begins[-1]
        assert last[0] == steps.stop and last[4] == result["final_leaves"] and 0 < last[2] <= .085+1e-12
        np.testing.assert_allclose(last[[1, 3]], ends[-1, 2], rtol=0, atol=1e-11)
        begins = begins[:-1]
    np.testing.assert_array_equal(begins[:, 0], ends[:, 0])
    np.testing.assert_allclose(begins[:, 1:3], ends[:, [1, 3]], rtol=0, atol=1e-11)
    np.testing.assert_array_equal(begins[:, 4], [result["leaves"]]+[r[3] for r in result["regrids"][:-1]])
    np.testing.assert_array_equal([r[0] for r in result["regrids"]], list(steps))
    history = {}
    for i, step in enumerate(steps):
        counts = np.asarray([flags[step, r] for r in range(1, 17)])
        marked = int(counts[:, 0].sum())
        assert (counts[:, 2] >= 0).sum() == 1
        if adaptive:
            assert 322 <= marked <= selection[step]["requested"]
            selection[step]["marked"] = marked
        else:
            assert marked == 125
        factor = 1 if step == 276 else 2
        coords = list(itertools.product(*(range(t*factor, (t+1)*factor) for t in target)))
        assert sorted(cells[step]) == coords
        sample = np.array([cells[step][xyz] for xyz in coords])
        assert np.ptp(sample[:, 0]) == 0
        rows = [v for (s, _, _), v in stages.items() if s == step]
        assert sum(r["leaves"] for r in rows) == begins[i, 4]
        fine = sum(r["leaves"] for r in rows if r["level"] == 13)
        # Transport uses the input leaves. Cooling follows the regrid,
        # so its counts describe the input to the next transport.
        _, time, old_count, new_count = result["regrids"][i]
        assert old_count == begins[i, 4]
        assert new_count == (begins[i+1, 4] if i+1 < len(steps) else result["final_leaves"])
        end_rows = cooling[str(step)]
        assert sum(r["leaf_updates"] for r in end_rows.values()) == new_count
        post_fine = end_rows["13"]["leaf_updates"]
        assert post_fine >= 8 * counts[:, 0].sum()
        for entry in end_rows.values():
            assert entry["step"] == step
            np.testing.assert_allclose(entry["time_code"], time, atol=1.e-11, rtol=0)
        if i:
            for level in range(8, 14):
                transport = sum(r["leaves"] for r in rows if r["level"] == level)
                assert transport == cooling[str(step-1)][str(level)]["leaf_updates"]
        if step == 276:
            assert fine == 0 and counts[:, 1].sum() == marked == (322 if adaptive else 125)
            if adaptive:
                selection[step]["census"] = first_refinement(log, result, prior, cooling, marked)
            else:
                assert result["regrids"][0][3] - baseline == 7*marked
        else:
            assert fine >= 1000
        history[step] = dict(a=sample[0, 0], child_count=len(coords), level13_leaves=fine,
                             level13_cooling_leaves=int(post_fine),
                             target_native_flag=int(counts[:, 2].max()), added_flags=int(counts[:, 1].sum()), before=describe(sample[:, 1:6]),
                             transported=describe(sample[:, 6:]), minimum_after_transport=min(r["internal"][1] for r in rows),
                             minimum_after_kick=min(r["post_min"] for r in rows))
    with open("response.csv") as f:
        ref, = [r for r in csv.DictReader(f) if r["method"] == method and float(r["dt"]) == .085]
    np.testing.assert_allclose(history[276]["transported"]["thermal_mean"],
                               float(ref["target_internal"]), rtol=1e-9, atol=0)
    report = dict(target=target, history=history, method=method, first_unpatched_leaves=baseline,
                  final_leaf_difference_vs_minmod=result["final_leaves"]-prior["final_leaves"],
                  scope="Fixed comoving volume. Four updates, only three after refinement. No convergence claim.")
    if adaptive:
        del report["final_leaf_difference_vs_minmod"]
        report.update(selection=selection, scope="Eight updates, seven after the first regrid. No convergence claim.")
    if mode == "patch":
        report["final_leaf_difference"] = report["final_leaf_difference_vs_minmod"]
    Path("patch.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
