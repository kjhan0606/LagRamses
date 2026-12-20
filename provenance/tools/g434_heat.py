"""Group 434 gas energy updates from recorded diagnostics, without new dumps."""
import json
import math
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g434_slope_pair import measure, check_start


def read_values(line):
    values = {key: float(value) for key, value in re.findall(r"(\w+)=\s*(\S+)", line)}
    assert all(map(math.isfinite, values.values()))
    return values


def inventory(text, stage, n):
    samples = text.split("RAR_GLOBAL_INVENTORY_V1"+stage)[1:]
    assert len(samples) == n
    records = []
    for i, entry in enumerate(samples):
        data = list(map(float, entry.split()[:21]))
        assert data[0] == i and data[2] == 18 and all(map(math.isfinite, data))
        records.append(data)
    return records


def read_case(path, n, ref):
    logs = [(path/f"rank_{rank}.log").read_text() for rank in range(8)]
    trial = measure("\n".join(logs), n)
    check_start(trial, ref)
    if n == 8:
        assert trial == ref
    clock = {}
    cooling = {}
    for line in logs[0].splitlines():
        if "[RAR_FRW_CLOCK]" in line:
            rec = read_values(line)
            if rec["level"] == 8:
                clock[len(clock)] = rec
        if "[RAR_COOLING_LEVEL]" in line:
            rec = read_values(line)
            entry = cooling.setdefault(int(rec["step"]), {})
            level = int(rec["level"])
            assert level not in entry
            entry[level] = rec
    pre = inventory(logs[0], "before_cooling", n)
    post = inventory(logs[0], "after_cooling", n)
    assert len(clock) == len(cooling) == n
    rows = []
    seconds = 0.
    for step in range(n):
        dt = clock[step]["seconds"]
        assert dt > 0
        if step:
            assert abs(clock[step]["end"]-clock[step]["dt"]-clock[step-1]["end"]) < 1e-11
        a = trial["aexp"][step]
        # List-directed inventories print 16 significant digits, level summaries 17.
        assert pre[step][1] == post[step][1] and math.isclose(pre[step][1], a, rel_tol=1e-15)
        assert all(math.isclose(x,y,rel_tol=1.e-10,abs_tol=1.e-19)
                   for i,(x,y) in enumerate(zip(pre[step],post[step],strict=True)) if i!=7)
        # The global inventories enclose level 8 cooling only. Finer levels
        # have already been cooled at this point in the recursive update.
        actual = post[step][7] - pre[step][7]
        level8 = cooling[step][8]
        change = level8["committed_energy_code"]
        error = abs(actual-change)/abs(pre[step][7])
        assert error < 2.e-10, (step, error)
        total = [0.,0.,0.]
        rhs_defect = {}
        volume = 0.
        for level, rec in cooling[step].items():
            volume += rec["leaf_updates"]*8.**(-level)
            assert rec["aexp"] == a and rec["time_code"] == clock[step]["end"]
            heat, loss, net = [rec[k+"_code"] for k in ("heating_rhs","cooling_rhs","committed_energy")]
            assert min(heat, loss) >= 0
            unit = rec["energy_unit_erg"]
            assert unit > 0 and unit == level8["energy_unit_erg"]
            for i, value in enumerate((heat, loss, net)):
                total[i] += value * unit
            rhs_defect[level] = math.fsum((net,-heat,loss))*unit
        assert volume == 1.
        seconds += dt
        rows.append(dict(step=step, a=a, end_seconds=seconds, seconds=dt, heating=total[0],
                         cooling=total[1], committed=total[2], residual=math.fsum(rhs_defect.values()),
                         level8_residual=rhs_defect[8], inventory_error=error,
                         residual_abs_by_level=sum(map(abs,rhs_defect.values()))))
    return trial, rows


def compare(trial, rows, duration):
    # Only a boundary interval may be partial. The interpolated number
    # assumes a constant rate within that interval. Save its full weight.
    weights = [min(1.,max(0., 1. + (duration-x["end_seconds"])/x["seconds"])) for x in rows]
    assert abs(sum(w*x["seconds"] for w,x in zip(weights,rows))-duration) < 1.e-12*duration
    keys = ("heating","cooling","committed","residual","level8_residual","residual_abs_by_level")
    values = {k:math.fsum(w*x[k] for w,x in zip(weights,rows)) for k in keys}
    values["residual_per_heating"] = values["residual"]/values["heating"]
    values["residual_per_cooling"] = values["residual"]/values["cooling"] if values["cooling"] else None
    partial = [dict(step=x["step"], fraction=w, full_interval={k:x[k] for k in keys})
               for w,x in zip(weights,rows) if 0 < w < 1]
    assert len(partial) <= 1
    return dict(common_erg=values, partial=partial, alerts_full_run=trial["levels"],
                global_reports_full_run=trial["nonpositive_global_reports"],
                full_seconds=rows[-1]["end_seconds"], a_final=rows[-1]["a"],
                max_level8_inventory_error=max(r["inventory_error"] for r in rows))


def main():
    ref = json.loads(Path("baseline.json").read_text())
    cases = {}
    for arg in sys.argv[1:]:
        label, path = arg.split("=")
        limiter, code = label.split("_")
        assert code in ("01","02","04") and limiter in ("minmod","moncen") and label not in cases
        cases[label] = read_case(Path(path), {"01":38, "02":18, "04":8}[code], ref[limiter])
    duration = min(rows[-1]["end_seconds"] for _,rows in cases.values())
    summary = {key:compare(trial,rows,duration) for key,(trial,rows) in cases.items()}
    result = dict(common_seconds=duration, summary=summary,
                  scope="Energy increments in erg, duration from z=99. RHS magnitudes by sign. "
                        "Alert counts span entire runs. Partial intervals use linear weights.")
    if "minmod_01" in cases:
        assert all(x["full_seconds"] >= summary["moncen_04"]["full_seconds"]
                   for x in summary.values())
        # The comparison between the two smaller steps is useful even
        # though the coarse run failed. A signed difference is no error bar.
        diff = {}
        for first, last in [("04","02"),("02","01")]:
            a, b = [summary["minmod_"+level] for level in (first,last)]
            diff[first+"_to_"+last] = dict(
                first_dt_ratio=cases["minmod_"+last][1][0]["seconds"]/cases["minmod_"+first][1][0]["seconds"],
                both_without_alerts=all(not c["alerts_full_run"] and not c["global_reports_full_run"] for c in (a,b)),
                fractional_change={k:b["common_erg"][k]/a["common_erg"][k]-1 if a["common_erg"][k] else None
                                   for k in ("heating","cooling","committed")})
        result["sensitivity"] = diff
    for name, data in [("budget",result), ("series",{k:v[1] for k,v in cases.items()})]:
        Path(name+".json").write_text(json.dumps(data,allow_nan=False,indent=2)+"\n")
    for key, row in summary.items():
        print(key, row["common_erg"], row["max_level8_inventory_error"])


if __name__ == "__main__":
    main()
