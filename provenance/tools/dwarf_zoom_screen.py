"""Consolidate mass ranks and resolution diagnostics without using any velocities."""
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

n = int(sys.argv[1])
assert n in (256, 512)

def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))

def index(rows, key="group_id"):
    result = {int(row[key]):row for row in rows}
    assert len(result)==len(rows)
    return result

groups = index(read("trace/groups.csv"))
sizes = index(read("regions/sizing.csv"))
centres = {x["group_id"]: x["centers"] for x in json.loads(Path("trace/centers.json").read_text())}
coverage = index([r for r in read("pair/coverage.csv") if r["side"]=="fine"])
pairs = index(read("pair/pairs.csv"), "fine")
ranks = defaultdict(dict)
for row in read("catalog/shortlist.csv"):
    g = int(row["group_id"])
    assert row["galaxy"] not in ranks[g]
    ranks[g][row["galaxy"]] = int(row["rank"])
    assert math.isclose(float(row["parent_m200c_msun"]),float(groups[g]["m200c"]),rel_tol=1e-8)
assert groups and groups.keys()==sizes.keys()==centres.keys()==ranks.keys()
shells = defaultdict(dict)
for row in read("aperture/centres.csv"):
    key = int(row["group_id"]),row["galaxy"]
    assert row["centre"] not in shells[key]
    shells[key][row["centre"]] = int(row["empty"])
assert set(shells)=={(g,label.split("_")[0]) for g in ranks for label in ranks[g]}
out=[]
for g in sorted(groups):
    r,s = groups[g],sizes[g]
    assert all(r[k]==s[k] for k in ("passes","all_above_500","lists"))
    assert len(centres[g])==5 and len(ranks[g])==int(r["lists"])
    counts = {}
    for gal in sorted({label.split("_")[0] for label in ranks[g]}):
        x = shells[g,gal]
        assert len(x)==5 and set(x)=={c["method"] for c in centres[g]}
        counts[gal] = dict(hop_empty=x["hop"],centres_with_empty=sum(v>0 for v in x.values()))
    if n==512:
        link = coverage[g]
        assert json.loads(link["ranks"])==ranks[g]
        status = link["status"]
        if status=="check_both_centers":
            p=pairs[g]
            assert p["coarse"]==link["partner"] and p["fine_passes"]==r["passes"]
            assert min(float(p[k]) for k in ("coarse_fraction","fine_fraction"))>.5
            status="stable" if p["both_pass"]=="True" else "failed_centre_or_neighbour"
            if status=="stable" and p["both_above_500"]!="True":
                status="marginal_centre_counts"
    else:
        status="coarse_replay_only"
    forecast=s["status"]=="forecast"
    if forecast:
        assert r["passes"]=="True" and all(c["crossing_bracketed"] for c in centres[g])
        low=min(c["n200c_equiv"] for c in centres[g])
        level=int(s["level"])
        assert level==(12 if low*(4096//n)**3>=1e6 else 13)
        minimum=low*(2**level//n)**3
        assert minimum>=1e6 and math.isclose(minimum,float(s["min_equiv"]))
        assert (low>=500)==(r["all_above_500"]=="True")
    out.append(dict(group_id=g,ranks=json.dumps(ranks[g],sort_keys=True),m200c=r["m200c"],
                    passes=r["passes"],all_above_500=r["all_above_500"],cross_resolution=status,
                    **{k:s[k] for k in ("status","level","min_equiv","cache_GiB","grafic_GiB")},
                    parent_shells=json.dumps(counts,sort_keys=True)))
if n==256:
    assert len(out)==12 and [r["group_id"] for r in out if r["status"]=="forecast"]==[973,1059]
    assert [r["group_id"] for r in out if r["status"]=="forecast" and r["all_above_500"]=="True"]==[1059]
    assert all(json.loads(r["parent_shells"])["DDO47"]["centres_with_empty"]==5 for r in out)
with open("screen.csv","x") as f:
    w=csv.DictWriter(f,fieldnames=out[0],lineterminator="\n")
    w.writeheader()
    w.writerows(out)
for label in sorted({key for v in ranks.values() for key in v}):
    subset=sorted((r for r in out if label in ranks[r["group_id"]]),key=lambda r:ranks[r["group_id"]][label])
    print(label,"ranked",len(subset),"forecasts in original rank order",
          [r["group_id"] for r in subset if r["status"]=="forecast"])
print("unique",len(out),"forecast",sum(r["status"]=="forecast" for r in out))
