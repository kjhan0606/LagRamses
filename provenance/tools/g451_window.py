"""Time and memory decisions for the G451 QUMOND stop at z=34."""
import json
import math
from pathlib import Path
import sys

from g451_budget import RUNS, project, series
from g451_resources import JOBS, peak, read_accounting


def fits(row,target):
    costs = row["windows"]
    if {str(k) for k in costs}!={"4","12"} or row["target_a"]!=target:
        raise ValueError("Unexpected epoch or time sample")
    hrs = max(w["hours"] for w in costs.values())
    factor = row["previous_max_ratio"]
    if not (all(w["hours"]>0 and w["steps"]>0 for w in costs.values())
            and math.isfinite(hrs*factor) and factor>=1
            and hrs==row["longest_hours"] and hrs*factor==row["stress_hours"]):
        raise ValueError("Inconsistent time estimate")
    ok = hrs*factor<46 and max(w["steps"] for w in costs.values())<=512
    if row["below_limits"] is not ok:
        raise ValueError("Inconsistent time decision")
    return ok


def split_times(budget,estimates):
    full=estimates["z39_to_z29"]
    first=estimates["z39_to_z34"]
    second=estimates["z34_to_z29"]
    if (budget!=full or fits(full,1/30) or full["stress_hours"]<46
            or not fits(first,1/35) or not fits(second,1/30)
            or not first["previous_max_ratio"]==second["previous_max_ratio"]==full["previous_max_ratio"]):
        raise ValueError("Split only a verified QUMOND wall overrun with two viable intervals")
    return first,second


def check_direct(accounting,stderr):
    if accounting.strip()=="1892584|COMPLETED|0:0":
        return "skip"
    if (accounting.strip()=="1892584|FAILED|1:0" and
            stderr.rstrip().endswith("\nValueError: check the measured rates and consider the intermediate epoch")):
        return "split"
    raise ValueError("Direct submission did not stop at the forecast check")


def check_gas(state):
    if (state["model"]!="q" or not math.isclose(state["aexp"],1/35,rel_tol=1.e-11)
            or state["checkpoint_bytes"]<=0 or state["leaves"]<=0
            or any(state[k]!=0 for k in ("particles","active_stars","cumulative_births","sinks"))):
        raise ValueError("Review the z34 gas and particle census")


def reforecast(past):
    """Include the new z34 cost in the empirical slowdown before the last restart."""
    factor=1.
    for i in range(1,len(past)):
        state=past[i][0]
        prev=past[i-1][0]
        if not (state["start_step"]==prev["end_step"] and
                math.isclose(state["start_a"],prev["a"],rel_tol=1.e-11)):
            raise ValueError("Discontinuous QUMOND history")
        prediction=project(past[:i],"q",state["a"])
        factor=max(factor,state["elapsed_s"]/3600/prediction["longest_hours"])
    out=project(past,"q",1/30,factor)
    if not fits(out,1/30):
        raise ValueError("Updated z34 projection exceeds the remaining allocation")
    return out


def inspect(mid):
    runs = mid.parent
    mid_id = int(mid.name.removeprefix("g451_z34_q_"))
    if mid.name!=f"g451_z34_q_{mid_id}" or mid_id<=0:
        raise ValueError("Unexpected z34 run")
    records=read_accounting("rss.psv")
    stats=peak(records,"q",[*JOBS["q"],mid_id])
    state=json.loads((mid/"summary.json").read_text())
    check_gas(state)
    past=[]
    for stage,num,marker,_,job in [*RUNS,("z34",6,"Z34",None,mid_id)]:
        d=runs/f"g451_{stage}_q_{job}"
        if (d/"COMPLETE").read_text().strip()!=f"G451_{marker}_VERIFIED q":
            raise ValueError("Missing verified parent")
        past.append(series(d,"q",num,dict(records[str(job)],JobIDRaw=str(job))))
    return dict(**stats,measured_midpoint=mid_id,forecast=reforecast(past))


if __name__=="__main__":
    print(json.dumps(inspect(Path(sys.argv[1])),indent=2,allow_nan=False))
