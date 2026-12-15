"""Compare actual force levels for the same Group 434 trace across three startups."""
import json
from pathlib import Path
import sys

from lcdm_g434_cic_audit import CHILDREN, summarize
from lcdm_g434_metal_pair import clocks
from lcdm_g434_thermal_pair import settings


def exposure(stage):
    rows = stage["calls"]
    if any(c["level"]>12 for c in rows):
        raise ValueError("L13 requires a separate coverage definition")
    coarse = sum(c["traced_visits"] for c in rows if c["level"]<12)
    drops = sum(c["traced_fallback"] for c in rows if c["level"]==12)
    total = sum(c["traced_visits"] for c in rows)
    all_visits = sum(c["all_visits"] for c in rows)
    if coarse+drops!=stage["traced_below_L12"] or not 0<total<=all_visits:
        raise ValueError("Inconsistent force level totals")
    fine = [c["traced_visits"] for c in rows if c["level"]==12]
    return dict(traced_visits=total,host_below_L12=coarse,L12_fallback=drops,
                fraction_below_L12=(coarse+drops)/total,
                L12_visits_per_call=fine,all_L12_calls_have_full_count=all(n==CHILDREN for n in fine),
                all_visits=all_visits,all_fallback=stage["all_fallback"])


def compare(control,thermal):
    cases = {"fixed":control/"fixed","adaptive":control/"adaptive","cooling":thermal/"adaptive"}
    settings((cases["adaptive"]/"effective.nml").read_text(),(cases["cooling"]/"effective.nml").read_text())
    expected = None
    result = {}
    for label,folder in cases.items():
        log = (folder/"run.log").read_text()
        state = json.loads((folder/"audit.json").read_text())
        calls = summarize(log)
        if json.loads(json.dumps(calls))!=json.loads((folder/"cic.json").read_text()):
            raise ValueError("CIC audit mismatch")
        match = [state[k] for k in ("phase","initial","density")]
        match += [clocks(log),[(key,[c["level"] for c in calls[key]["calls"]]) for key in ("move","sync")]]
        if expected is not None and expected!=match:
            raise ValueError("Different particles, clocks or order of force evaluations")
        expected = match
        result[label] = {key:exposure(calls[key]) for key in ("move","sync")}
        result[label]["final_grids"] = state["step"]["final_grids"]
    return dict(scope="Repeated CIC visits, separately by operator, through one coarse update",
                trace_ids=CHILDREN,clocks=expected[3],cases=result)


if __name__=="__main__":
    print(json.dumps(compare(*map(Path,sys.argv[1:])),indent=2,allow_nan=False))
