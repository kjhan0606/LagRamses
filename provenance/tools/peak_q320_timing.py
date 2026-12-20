"""Forecast remaining cost using only finished updates in the log prefix."""
from pathlib import Path
import csv
import json
import re
import statistics as st


def table(file, start):
    log = Path(file).read_text()
    parts = re.split(r"Time elapsed since last coarse step:\s*([.0-9]+) s",log)
    out = []
    for body,sec in zip(parts[::2],parts[1::2]):
        step = start+len(out)
        assert re.findall(r"Main step=\s*(\d+)",body)==[str(step)]
        assert re.findall(r"RAR_QUMOND_EVOLVE_END_V1\s+(\d+)",body)==[str(step)]
        pub = [r.split()[:10] for r in body.split("RAR_QUMOND_PUBLICATION_V1")[1:]]
        assert len(pub)>=2 and all(int(r[0])==step for r in pub)
        it = sum(int(r[3])+int(r[4]) for r in pub)
        assert it>0 and float(sec)>0
        out.append(dict(log=file,step=step,seconds=float(sec),
                        first_leaves=int(pub[0][2]),last_leaves=int(pub[-1][2]),
                        changed=int(pub[0][2]!=pub[-1][2]),
                        solves=sum(int(r[3])+int(r[4])>0 for r in pub),
                        iterations=it,sec_per_iteration=float(sec)/it))
    return out


parent = table("parent.log",8)
current = table("rank_0.log",160)
assert [r["seconds"] for r in parent]==json.loads(Path("parent.json").read_text())["step_seconds"]
assert len(current)>=57 and current[-1]["step"]<320
with open("steps.csv","w",newline="") as f:
    w = csv.DictWriter(f,list(parent[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(parent+current)
result = {}
for label,group in (("parent",parent[1:-1]),("early",current[1:13]),
                    ("tail",current[-12:]),("all",current[1:])):
    result[label] = dict(n=len(group),changed=sum(t["changed"] for t in group),
                         **{k:st.median(t[k] for t in group)
                            for k in ("seconds","iterations","sec_per_iteration","solves")})
for changes in (0,1):
    g = [t for t in current[1:] if t["changed"]==changes]
    if g:
        result["change"+str(changes)] = dict(n=len(g),median=st.median(t["seconds"] for t in g))
elapsed = sum(t["seconds"] for t in current)
left = 161-len(current)
result.update(last=current[-1]["step"],remaining=left,measured_hours=elapsed/3600,
              seconds_available_per_step=(22*3600-elapsed)/left,
              replay_budget=48*3600/161)
for key in ("early","tail"):
    result[key]["replay_hours"] = (elapsed+left*result[key]["seconds"])/3600
Path("forecast.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("TIMING_VERIFIED")
