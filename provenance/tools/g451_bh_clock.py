"""Audit the saved interval of the G451 restart experiment 1923418."""
from collections import defaultdict
import csv
from decimal import Decimal
import json
import math
from pathlib import Path
import sys

from g451_bh_sums import events, event_pair

# Compiled 057190887c. Different output formats use different mass units.
CSV_SOLAR = 1.98892e33
AGN_SOLAR = 1.98847e33
C = 2.99792458e10


def require(ok, label):
    if not ok:
        raise ValueError(label)


def info(folder, num):
    path = folder/f"output_{num:05d}/info_{num:05d}.txt"
    keys = {"nstep_coarse", "aexp", "time", "unit_l", "unit_d"}
    values = {}
    for line in path.read_text().splitlines():
        k, _, v = line.partition("=")
        if k.strip() in keys:
            require(k.strip() not in values, "duplicate info field")
            values[k.strip()] = float(v.replace("D","E"))
    require(values.keys() == keys and all(map(math.isfinite,values.values())), "snapshot units")
    return values


def sink_history(path):
    rows = {}
    with path.open() as f:
        for fields in csv.reader(f):
            require(len(fields) == 10, "sink CSV width")
            key = int(fields[0]), int(fields[3])
            require(key not in rows and all(math.isfinite(float(v)) for v in fields), "bad sink CSV")
            value = Decimal(fields[4].strip())
            require(value > 0 and len(value.as_tuple().digits) == 7, "expected ES14.6 mass")
            # Half the last printed place, in the CSV convention.
            half = float(Decimal(5).scaleb(value.as_tuple().exponent - 1))
            rows[key] = float(value), half, float(fields[8]), float(fields[1])
    return rows


def interval(before, after, net, unit):
    delta = after[0]-before[0]
    uncertainty = before[1]+after[1]
    exact = net*unit/CSV_SOLAR
    error = abs(delta-exact)
    return dict(csv_mass_change=delta, csv_rounding_bound=uncertainty,
                expected_csv_mass_change=exact, within_printed_precision=error <= uncertainty,
                net_mass_msun=net*unit/AGN_SOLAR, csv_supply_code=after[2])


def trace(root, model, ranks, nvar, sinks, number):
    folders = [root/model/arm for arm in ("cut","control","expanded")]
    start = info(folders[0],number)
    end = info(folders[1],number+1)
    require(end == info(folders[2],number+1), "endpoint units differ")
    mass = start["unit_l"]**3 * start["unit_d"]
    require(math.isclose(mass,end["unit_l"]**3 * end["unit_d"],rel_tol=1e-12), "mass unit drift")
    first, limit = int(start["nstep_coarse"]), int(end["nstep_coarse"])
    require(first == 4 and limit == (5 if model == "l" else 8), "unexpected step range")
    before = sink_history(folders[0]/"sink_log.csv")
    logs = [sink_history(p/"sink_log.csv") for p in folders[1:]]
    require(logs[0] == logs[1] and set(logs[0]) == {
        (i,b) for i in range(first+1,limit+1) for b in sinks}, "sink CSV sequence")
    require(max(k[0] for k in before) == first, "input CSV step")
    history = {**before,**logs[0]}
    for header,step in ((start,first),(end,limit)):
        for b in sinks:
            require(math.isclose(history[step,b][3],header["aexp"],rel_tol=5e-7), "wrong CSV epoch")
    groups = defaultdict(list)
    for rank in range(ranks):
        streams = [events(d/f"rank_{rank}.log") for d in folders[1:]]
        for x,y in zip(*streams,strict=True):
            key, vals = event_pair(x,y,nvar)
            require(float(x[9]) == .1, "radiative efficiency")
            for row in vals:
                require(math.isclose(row[2],row[0]*.1*mass*C*C,rel_tol=1.e-12), "radiated energy")
            groups[key].append((float(x[5]),vals))
    expected = {(t,b) for t in range(first,limit+int(model=="l")) for b in sinks}
    require(set(groups) == expected, "unexpected set of coarse steps or black holes")
    result = []
    for (t,b),rows in sorted(groups.items()):
        require(len(rows)==2109, "cloud count")
        times = sorted(set(x[0] for x in rows))
        require(all(math.isfinite(v) and start["time"]-1e-10 <= v <= end["time"]+1e-10
                    for v in times), "receipt outside run")
        if t == limit:
            require(all(math.isclose(v,end["time"],rel_tol=1e-12) for v in times), "terminal time")
        pairs = [v for _,v in rows]
        net = [math.fsum(p[k][1] for p in pairs) for k in (0,1)]
        record = dict(step=t,sink=b,times=times,events=len(rows),in_saved_interval=t<limit,
                      gross_code=math.fsum(p[0][0] for p in pairs),net_code=net,
                      changed_net=sum(p[0][1] != p[1][1] for p in pairs),
                      changed_any=sum(p[0] != p[1] for p in pairs),
                      max_net_ulps=max(abs(a[1]-c[1])/max(math.ulp(a[1]),math.ulp(c[1])) for a,c in pairs))
        if t < limit:
            record["growth"] = [interval(history[t,b],history[t+1,b],v,mass) for v in net]
        result.append(record)
    report = dict(unit_g=mass,start=start,end=end,steps=result)
    if model == "l":
        state = json.loads((folders[1]/"agn_coarse_state_v1.jsonl").read_text())
        require(state["nstep_coarse"]==limit and state["sink_id"]==1
                and state["ledger_phase"]=="pre_feedback_pre_reset", "AGN stage")
        physical = state["mass_code"]*state["unit_mass_cgs"]
        require(math.isclose(physical/AGN_SOLAR,state["mass_msun"],rel_tol=1e-13), "mass convention")
        v,err,_,_ = history[limit,1]
        require(abs(physical/CSV_SOLAR-v) <= err, "CSV mass")
        report["conversion"] = dict(agn_msun=state["mass_msun"],csv=v,expected_csv=physical/CSV_SOLAR)
        report["before_feedback_net_code"] = state["coarse_accreted_bh_mass_code"]
    return report


def validate(reports):
    for report in reports.values():
        for row in report["steps"]:
            if row["in_saved_interval"]:
                require(all(r["within_printed_precision"] for r in row["growth"]), "unexplained mass change")
    l = reports["l"]
    require(all(math.isclose(v,l["before_feedback_net_code"],rel_tol=1e-12)
                for v in l["steps"][0]["net_code"]), "pre-feedback mass growth")


if __name__ == "__main__":
    root = Path(sys.argv[1])
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=2) as pool:
        left = pool.submit(trace,root,"l",16,18,[1],2)
        right = pool.submit(trace,root,"q",4,19,[1,2],1)
        out = dict(l=left.result(),q=right.result())
    with Path("intervals.json").open("x") as f:
        print(json.dumps(out,indent=2,allow_nan=False),file=f)
    validate(out)
