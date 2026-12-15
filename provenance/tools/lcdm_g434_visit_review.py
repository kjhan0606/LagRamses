"""Raw CIC counts from a finished solver. The cooling inventory remains unverified."""
from pathlib import Path
import json
import contextlib
import math
import re
import sys

from lcdm_g434_cic_audit import summarize
from lcdm_g434_force_exposure import exposure
from lcdm_g434_startup_audit import audit
from lcdm_g434_metal_pair import clocks
from lcdm_g434_thermal_pair import settings


def review(thermal,ref,control=None):
    current=thermal/"adaptive"
    ref=ref/"adaptive"
    settings((ref/"effective.nml").read_text(),(current/"effective.nml").read_text())
    earlier=json.loads((ref/"audit.json").read_text())
    state=audit(current,cooling_reference=earlier)
    log=(current/"run.log").read_text()
    parts=re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(before_cooling|after_cooling)\s+",log)
    if parts[1::2]!=["before_cooling","after_cooling"]:
        raise ValueError("Cooling inventory pair required")
    a,b=([float(x) for x in part.split()[:33]] for part in parts[2::2])
    if (len(a)!=33 or a[:7]!=b[:7] or a[8:]!=b[8:] or a[2]!=18 or
        a[22]!=state["initial"]["total_particles"] or any(a[24:29]+a[30:]) or
        not all(map(math.isfinite,a+b)) or not math.isclose(a[23],1.-.04930169880390167/.3149999976158142,rel_tol=1e-8)):
        raise ValueError("Additional particle or gas inventory failure")
    full=summarize(log)
    last={}
    for row in full["move"]["calls"]:
        level=row["level"]
        if level==8:
            break
        last[level]=row["all_visits"]
    if set(last)!={9,10,11,12} or parts[0].count("RAR_TRACE_CIC_V1 1 ")!=8*15:
        raise ValueError("Unexpected pre-cooling move order")
    expected=sum((lev-9)*n for lev,n in last.items())
    out=dict(scope="Raw force evaluation counts only. Thermal linked-list audit failed.",
        thermal_inventory_passed=False,unique_slots=a[22],dm_mass=a[23],
        repeated_slots=a[29],last_move_by_level=last,all_ancestors_active_estimate=expected,
        observed_minus_estimate=a[29]-expected,cases={})
    for label,folder in ([("cooling",current)] if control is None else
                         [("cooling",current),("fixed",control/"fixed"),("adaptive",control/"adaptive")]):
        raw=(folder/"run.log").read_text()
        calls=summarize(raw)
        if folder!=current:
            other=json.loads((folder/"audit.json").read_text())
            for k in ("initial","phase","density"):
                if json.loads(json.dumps(state[k]))!=other[k]:
                    raise ValueError("Initial mismatch "+k)
            if clocks(raw)!=clocks(log):
                raise ValueError("Different clocks")
            for k in ("move","sync"):
                if [v["level"] for v in calls[k]["calls"]]!=[v["level"] for v in full[k]["calls"]]:
                    raise ValueError("Different operator order")
        out["cases"][label]={k:exposure(calls[k]) for k in ("move","sync")}
    return out


if __name__=="__main__":
    with contextlib.redirect_stdout(sys.stderr):
        report=review(*map(Path,sys.argv[1:]))
    print(json.dumps(report,indent=2,allow_nan=False))
