"""Compare remapped and zero-start gravity on the same eight Group 434 updates."""
import json
import math
import re
import sys
from pathlib import Path


def relative(x, y):
    assert math.isfinite(x) and math.isfinite(y) and x > 0 and y > 0
    return abs(y - x) / x


def load_run(archive, logs, warm):
    summary = json.loads((archive / "summary.json").read_text())
    patch = json.loads((archive / "patch.json").read_text())
    assert summary["completed_steps"] == 8 and summary["final_coarse_step"] == 284
    assert len(summary["iterations"]) == len(summary["rms_force"]) == len(summary["relative_residuals"]) == 25
    assert len(summary["regrids"]) == 8
    log = (logs / "rank_0.log").read_text()
    elapsed = list(map(float, re.findall(r"Time elapsed since last coarse step:\s*([0-9.]+) s", log)))
    assert len(elapsed) == 8 and min(elapsed) > 0
    publications, guesses, grids = [], [], []
    for line in log.splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "RAR_QUMOND_PUBLICATION_V1":
            publications.append((int(fields[1]), float(fields[2])))
        elif fields[0] == "RAR_QUMOND_REGRID_GUESS_V1":
            guesses.append((len(publications), int(fields[1]), float(fields[2])))
        elif fields[0] == "RAR_QUMOND_MPI_REGRID_V1":
            grids.append((len(publications)-1, int(fields[1]), float(fields[2])))
    expected = [(2+3*i, int(s), t) for i, (s, t, _, _) in enumerate(summary["regrids"])]
    assert len(publications) == 25 and grids == expected
    assert all(publications[j] == (s, t) for j, s, t in grids)
    assert guesses == (expected if warm else []), "wrong initial-guess sequence"
    cells, centers = {}, {}
    for rank in range(16):
        for line in (logs / f"rank_{rank}.log").read_text().splitlines():
            if line.startswith("G434_CELL_V1"):
                row = line.split()
                key = tuple(map(int, row[1:3]+row[4:7]))
                assert key not in cells and len(row) == 18
                rho, px, py, pz, energy = map(float, row[-5:])
                thermal = energy - 0.5*(px**2+py**2+pz**2)/rho
                assert rho > 0 and thermal > 0
                cells[key] = (rho, thermal)
            elif line.startswith("G434_CENTER_V1"):
                row = line.split()
                key = tuple(map(int, row[1:2]+row[3:6]))
                assert key not in centers
                centers[key] = float(row[-1])
    assert len(cells) == 57 and len(centers) >= 18
    return summary, patch, cells, centers, elapsed


def compare(cold, candidate):
    ref, p, cells, centers, elapsed = cold
    run, q, other, selected, time = candidate
    assert p["target"] == q["target"] and p["method"] == q["method"] == "HLLC1"
    assert cells.keys() == other.keys()
    for k in ("timesteps", "initial_time", "final_time", "initial_scale_factor", "final_scale_factor"):
        assert run[k] == ref[k], k
    rows = []
    for i, step in enumerate(range(276, 284)):
        j = 2 + i*3
        keys = [k for k in cells if k[0] == step]
        assert len(keys) == (1 if not i else 8)
        a, b = p["history"][str(step)], q["history"][str(step)]
        assert ref["regrids"][i][:2] == run["regrids"][i][:2]
        rows.append(dict(step=step, leaf_delta=run["regrids"][i][3]-ref["regrids"][i][3],
                         level13_cooling_delta=b["level13_cooling_leaves"]-a["level13_cooling_leaves"],
                         regrid_iterations=[x["iterations"][j] for x in (ref, run)],
                         seconds=[elapsed[i], time[i]],
                         max_density_fraction=max(relative(cells[k][0], other[k][0]) for k in keys),
                         max_thermal_fraction=max(relative(cells[k][1], other[k][1]) for k in keys),
                         min_thermal=[min(x[k][1] for k in keys) for x in (cells, other)]))
    changed = sorted(centers.keys() ^ selected.keys())
    def iterations(x, indexes):
        return sum(sum(x["iterations"][i]) for i in indexes)
    return dict(steps=rows, changed_center_events=changed,
                max_common_score_fraction=max(relative(centers[k], selected[k]) for k in centers.keys() & selected.keys()),
                identical_selection=p["selection"] == q["selection"],
                iterations_all=[iterations(x, range(25)) for x in (ref, run)],
                iterations_regrid=[iterations(x, range(2, 25, 3)) for x in (ref, run)],
                max_relative_residual=[max(map(max, x["relative_residuals"])) for x in (ref, run)],
                seconds_total=[sum(elapsed), sum(time)],
                max_force_rms_fraction=max(map(relative, ref["rms_force"], run["rms_force"])),
                gas_mass_fraction=relative(ref["gas_mass"], run["gas_mass"]),
                gas_energy_fraction=relative(ref["final_gas_energy"], run["final_gas_energy"]),
                stars_sinks=[[x["stars"], x["sinks"]] for x in (ref, run)],
                limits="Pairs list cold then candidate. RMS amplitudes do not measure pointwise force errors. "
                       "The 57 transport samples precede each regrid. Only seven updates use remapped solutions. "
                       "Elapsed times include communication and depend on placement.")


if __name__ == "__main__":
    control, original, test = map(Path, sys.argv[1:])
    cold = load_run(control, original, False)
    if str(test) == "control":
        result = compare(cold, cold)
        assert result["max_force_rms_fraction"] == 0 and result["identical_selection"]
        assert all(row["max_thermal_fraction"] == 0 for row in result["steps"])
        try:
            load_run(control, original, True)
        except AssertionError as error:
            assert str(error) == "wrong initial-guess sequence"
        else:
            raise AssertionError("accepted a cold run as a remap")
        result["scope"] = "Cold self-comparison only. Missing warm markers correctly rejected."
    else:
        result = compare(cold, load_run(test, test, True))
        result["scope"] = "Group 434 diagnostic 1796115 versus 1797575"
    print(json.dumps(result, indent=2, allow_nan=False))
