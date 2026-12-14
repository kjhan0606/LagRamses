"""Cross-check matched Group 434 raw masks before the diagnostic reader."""
import json
from pathlib import Path
import sys

MARKED = (15116, 112271, 863779, 6773303, 54186424)
TRACE = 2196 * 16**3


def check(old, new, trace):
    if trace["traced_children"] != TRACE or trace["domain_shift_xyz"] != [-50, 119, 10]:
        raise ValueError("Unexpected trace size or registration")
    report = {"scope": "Raw gas only. Reader initialization and evolution remain unverified."}
    for z, data in ((49, old), (99, new)):
        if (data["candidate_group"] != 434 or data["initial_redshift"] != z
                or data["domain_shift_base_cells_xyz"] != trace["domain_shift_xyz"]
                or data["traced_parent_cells"] != 2196
                or data["status"] != "GRAFIC_GEOMETRY_AND_FINITE_FIELDS_CHECKED"
                or set(data["levels"]) != set(map(str, range(8, 13)))):
            raise ValueError("Unexpected geometry report")
        key = f"z{z}"
        inside = trace[key]
        levels = {}
        for level, count in enumerate(MARKED, 8):
            marked = data["levels"][str(level)]["refmap_marked_fields"]
            gas = marked["ic_deltab"]
            bad = gas["delta_le_minus_one_count"]
            low = gas["below_tenth_background_count"]
            if (marked["cell_count"] != count or not 0 <= bad <= low <= count
                    or (gas["min"] <= -1) != bool(bad) or (gas["min"] < -.9) != bool(low)):
                raise ValueError(f"Inconsistent mask or density at z={z} L{level}")
            levels[str(level)] = dict(nonpositive=bad, below_floor=low, marked=count)
        if z == 49 and bad != 34:
            raise ValueError("Baseline L12 nonpositive count changed")
        a, b = inside["nonpositive"], inside["below_floor"]
        if (not 0 <= a <= b <= TRACE or not 0 <= bad-a <= low-b <= count-TRACE
                or not gas["min"] <= inside["min_delta"]
                or (inside["min_delta"] <= -1) != bool(a)
                or (inside["min_delta"] < -.9) != bool(b)):
            raise ValueError("Trace inconsistent with enclosing L12 mask")
        report[key] = dict(marked_by_level=levels, traced=inside,
                           marked_L12_outside_trace=dict(nonpositive=bad-a, below_floor=low-b,
                                                         cells=count-TRACE))
    for label, field in (("nonpositive", "nonpositive"), ("floor", "below_floor")):
        t = trace[label+"_transitions"]
        if (min(t["resolved"], t["persistent"], t["new"]) < 0
                or t["resolved"]+t["persistent"] != trace["z49"][field]
                or t["new"]+t["persistent"] != trace["z99"][field]
                or t["resolved"]+t["persistent"]+t["new"] > TRACE):
            raise ValueError("Trace transitions inconsistent with epoch totals")
        report[label+"_transitions"] = t
    return report


if __name__ == "__main__":
    root = Path(sys.argv[1])
    names = ("geometry_z49.json", "geometry_z99.json", "trace_density.json")
    print(json.dumps(check(*(json.loads((root/name).read_text()) for name in names)),
                     indent=2, allow_nan=False))
