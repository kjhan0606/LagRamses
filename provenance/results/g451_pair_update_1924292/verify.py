"""Recompute the mass fractions, ring checks and review the continuation."""
import csv
import gzip
import json
import math
from pathlib import Path


def read(f):
    return json.loads(Path(f).read_text())


def rows(f):
    with gzip.open(f,"rt") as stream:
        return list(csv.DictReader(stream))


assert __debug__
s,rot,data=map(read,("report.json","rotation/rotation.json","measurements.json"))
assert s["stage"]==rot["stage"]=="z29" and s["scope"]=="pair"
assert s["below_both"]==s["rings"]==36
sources=[rows(f) for f in ("../g451_region_history_1860287/parent_cells.csv.gz",
          "../g451_pair_update_1923299/sample.csv.gz","sample.csv.gz")]
ids=[[a["parent_id"] for a in tbl] for tbl in sources]
assert len(set(ids[0]))==2015 and ids[0]==ids[1]==ids[2]
for m,step,n in (("l",1340,2),("q",959,4)):
    row=s["models"][m]
    assert row["step"]==step and math.isclose(row["aexp"],1/30,rel_tol=1e-12)
    assert row["births"]==row["sinks"]==row["active_stars"]==0
    initial,last,now=[[float(v[m+"_"+t]) for v in tbl]
                      for t,tbl in zip(("initial","z39","z29"),sources)]
    avg=math.fsum(now)/2015
    x,y=(math.fsum(now)/math.fsum(q)-1 for q in (initial,last))
    gain=sum(a>b for a,b in zip(now,last))
    assert row["full"]["gaining_since_last"]==gain
    for v,k in zip((avg,x,y),("density_over_mean","change_since_z99","change_since_last")):
        assert math.isclose(v,row["full"][k],rel_tol=1.e-10)
    profiles=rot["models"][m]["profiles"]
    assert len(profiles)==n and rot["models"][m]["radial_velocity_frame"]=="proper"
    for k,profile in profiles.items():
        assert not profile["intervals"] and not profile["isolated_samples"]
        original=data["centre_rings"][m]["profiles"][k]["rings"]
        assert [r["r_kpc"] for r in original]==[.25,.5,1.,2.,4.,8.]
        for rec,sample in zip(original,profile["samples"],strict=True):
            h=rot["models"][m]["hubble_kms_per_kpc"]*rec["r_kpc"]
            vr=rec["vr_kms"]+h
            rms=math.sqrt(rec["vr_rms_kms"]**2+2*h*rec["vr_kms"]+h*h)
            assert math.isclose(vr,sample["vr_mean_proper_kms"])
            assert math.isclose(rms,sample["vr_rms_kms"]) and rec["vphi_kms"]==sample["vphi_kms"]
            assert abs(sample["vphi_kms"])<min(rms,rec["sigma_phi_kms"]) and sample["direction"]==0
    v=profiles["tag"]["samples"][-1]
    assert not {"radial_resolution","centre_cell"} & set(v["flags"])
    print(m,"mean, gain count, % since z99 and z39",avg,gain,x*100,y*100)
    print(m,"8 kpc mean Vphi, proper Vr, sigma_phi",v["vphi_kms"],v["vr_mean_proper_kms"],v["sigma_phi_kms"])
jobs=read("forward/jobs.json")
assert jobs=={"l":"1927798","q":"1927799","pair":"1927800"}
plan=read("forward/plan.json")
assert plan["parents"]=={"l":"1923828","q":"1913546"} and plan["target_z"]==24
for m,info in plan["models"].items():
    d=info["policy"]
    assert d["expected_new_dumps"]==d["noutput"]==1 and d["expected_backups"]==0
    assert d["scheduled_aout"]==1/25 and d["periodic_steps"]==d["fbackup"]==10**9
assert plan["expected_pair_bytes"]==sum(t["policy"]["estimated_dump_bytes"] for t in plan["models"].values())
assert plan["free_bytes"]>2*plan["expected_pair_bytes"]+8*1024**3
print("z24",jobs,plan["expected_pair_bytes"],"bytes expected")

previous=read("local/z39.json")
current=read("local/report.json")
assert previous["redshift"]==39 and current["redshift"]==29
assert current["common"]==8091988
with gzip.open("local/peaks.json.gz","rt") as stream:
    peaks=json.load(stream)
for m,count in (("l",1476),("q",0)):
    assert previous["models"][m]["common"]["all"]["contracting_both"]==0
    summary=current["models"][m]["common"]["all"]
    selected=[p for p in peaks[m] if p["common"]]
    assert len(selected)==summary["maxima"]==count
    contraction=[p for p in selected if max(p["rates"])<0]
    assert len(contraction)==summary["contracting_both"]==int(m=="l")
    if contraction:
        assert contraction[0]["xyz"]==[2066,2019,2000]
        print(m,contraction)
