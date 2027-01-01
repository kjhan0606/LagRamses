"""Check the compact growth budget from Grammar without opening a snapshot."""
import csv
import hashlib
import json
import math
from decimal import Decimal
from pathlib import Path

assert __debug__
ref = {Path(k):h for h,k in (line.split() for line in Path("parents.sha256").read_text().splitlines())}
data = json.loads(Path("intervals.json").read_text())


def original(name, path):
    p = Path(name)
    values = [v for k,v in ref.items() if str(k).endswith("/"+path)]
    assert values == [hashlib.sha256(p.read_bytes()).hexdigest()]
    return p


def log(m, role, arm):
    f = original(m+"."+role+".csv", m+"/"+arm+"/sink_log.csv")
    with f.open() as stream:
        return {(int(row[0]),int(row[3])):Decimal(row[4].strip()) for row in csv.reader(stream)}


for m in "lq":
    saved = data[m]
    first, last = (int(saved[t]["nstep_coarse"]) for t in ("start","end"))
    cuts = log(m,"start","cut")
    final = log(m,"end","control")
    assert final == log(m,"end","expanded")
    rows = [row for row in saved["steps"] if first <= row["step"] < last]
    assert len(rows) == len(final) == (1 if m == "l" else 8)
    assert all(row["in_saved_interval"] and row["changed_any"]==0 and row["events"]==2109 for row in rows)
    assert {(row["step"]+1,row["sink"]) for row in rows} == set(final)
    print(m, "events",sum(row["events"] for row in rows))
    for b in sorted({k[1] for k in final}):
        a,z = cuts[first,b],final[last,b]
        bound = sum(Decimal(10)**x.as_tuple().exponent for x in (a,z))/2
        diff = z-a
        acc = math.fsum(row["net_code"][0] for row in rows if row["sink"]==b)
        csv_units = acc*saved["unit_g"]/1.98892e33
        assert abs(csv_units-float(diff)) <= float(bound)
        print(m,b,"growth in solar masses",format(acc*saved["unit_g"]/1.98847e33,".8f"),
              "CSV difference and expected value",diff,format(csv_units,".8f"),"bound",bound)
    extra = [row for row in saved["steps"] if not row["in_saved_interval"]]
    if m == "q":
        assert not extra and all(r["growth"][0]["csv_supply_code"]==0 for r in rows)
    else:
        state = json.loads(original("agn.jsonl","l/control/agn_coarse_state_v1.jsonl").read_text())
        assert math.isclose(acc,state["coarse_accreted_bh_mass_code"],rel_tol=1e-13)
        assert len(extra)==1 and extra[0]["step"]==last and extra[0]["changed_any"]==2109
        assert extra[0]["times"]==[saved["end"]["time"]]
        raw,expanded = extra[0]["net_code"]
        print("l extra net fraction",format(raw/acc,".10g"))
        print("l extra relative change",format((expanded-raw)/raw,".10g"))
        print("l mass conversion ratio",format(1.98892/1.98847,".10g"))
