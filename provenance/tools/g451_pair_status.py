"""Read one submitted G451 continuation and both live Slurm records without submitting work."""
import csv
from datetime import datetime
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import sys

from g451_l12_restart_status import status
from g451_z29_status import receipt, paired_eta, KST


def require(ok, message):
    if not ok:
        raise ValueError(message)


def inputs(folder):
    require((folder/"COMPLETE").read_text().strip()=="G451_FORWARD_SUBMITTED"
            and not (folder/"FAILED").exists(), "unfinished submission")
    manifest = (folder/"artifacts.sha256").read_text().splitlines()

    def checked(name):
        raw = (folder/name).read_bytes()
        digest = sha256(raw).hexdigest()
        require([line for line in manifest if line[64:]=="  "+name]==[digest+"  "+name],
                "invalid submission record "+name)
        return raw

    plan, ids = [json.loads(checked(f)) for f in ("plan.json","jobs.json")]
    records = [json.loads(row) for row in checked("children.jsonl").splitlines()]
    require(all(re.fullmatch("[1-9][0-9]*",ids[m]) for m in ("l","q","pair"))
            and len({ids[m] for m in ("l","q","pair")})==3, "invalid jobs")
    start,z = plan["source_z"],plan["target_z"]
    require(plan["mode"]==f"--same-z{start}" and 0<=z<start<=29, "unexpected route")
    jobs, options = {}, {}
    for m, ranks in (("l",32),("q",64)):
        item = plan["models"][m]
        p = item["policy"]
        record, = [r for r in records if r["role"]==m]
        name = f"rar-g451-z{z}-{m}"
        digest = sha256(checked(f"{m}/effective.nml")).hexdigest()
        cap = p["nstepmax"]-p["start_step"]
        require(record["id"]==ids[m] and "--job-name="+name in record["argv"]
                and digest==item["effective_sha256"] and digest in record["argv"]
                and p["model"]==m and p["reader_ranks"]==ranks and p["route"]==f"same{start}"
                and p["hydro_transport"]=="llf_sonic_minmod" and cap in (512,1024)
                and math.isclose(p["start_aexp"],1/(1+start),rel_tol=1e-11)
                and math.isclose(p["scheduled_aout"],1/(1+z),rel_tol=1e-11)
                and p["noutput"]==p["expected_new_dumps"]==1 and p["expected_backups"]==0
                and p["output_number"]==p["input_number"]+1, "invalid writer "+m)
        jobs[m] = (ids[m],name,z,ranks,p["start_step"],p["start_aexp"],digest)
        options[m] = dict(number=p["output_number"],cap=cap)
    pair, = [r for r in records if r["role"]=="pair"]
    require(pair["id"]==ids["pair"] and all(ids[m] in pair["argv"] for m in jobs),
            "wrong paired analysis")
    return jobs,options,ids["pair"]


def sample(base,folder,bills,now):
    jobs,options,pair = inputs(folder)
    table = {r["JobIDRaw"]:r for r in bills}
    require(len(bills)==2 and set(table)=={spec[0] for spec in jobs.values()}, "wrong Slurm records")
    result = {}
    for m,spec in jobs.items():
        job,_,z,*_ = spec
        row = result[m] = status(base,m,table,now,jobs=jobs,cap=options[m]["cap"])
        if row.get("has_verified_marker"):
            row["checkpoint"] = receipt(base/f"g451_z{z}_{m}_{job}",m,spec,**options[m])
        if row.get("windows"):
            row["at_risk"] = [n for n,w in row["windows"].items() if n>=4 and
                              (w["step_margin"]<0 or w["minimum_wall_margin_s"]<=0)]
    return dict(models=result,pair=paired_eta(list(result.values())),pair_analysis=pair,
                as_of=now.isoformat(timespec="seconds"),
                scope="Local step rate to the next epoch only. Excludes output and validation. "
                      "Writer receipts check metadata and size. Counts cover the whole box.")


if __name__=="__main__":
    base,folder,table = map(Path,sys.argv[1:])
    with table.open() as stream:
        bills = list(csv.DictReader(stream,delimiter="|"))
    print(json.dumps(sample(base,folder,bills,datetime.now(KST)),indent=2,allow_nan=False))
