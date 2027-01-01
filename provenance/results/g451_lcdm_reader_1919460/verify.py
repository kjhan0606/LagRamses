"""Verify the saved Slurm receipts against the actual submission arguments."""
import csv, hashlib, json, shlex, re, subprocess
from pathlib import Path

def rows(filename):
    with open(filename) as f:
        return list(csv.reader(f,delimiter="|"))

def deps(s):
    return set(re.findall(r"(?<=:)\d+",s))

repo = Path(__file__).resolve().parents[3]
spool = {name:h for h,name in (s.split() for s in Path("spooled.sha256").read_text().splitlines())}
replaced = rows("replacement.psv")[1:]
mapping = {r[0]:r[1] for r in replaced}
assert len(replaced) == len(mapping) == len(set(mapping.values())) == 10
parent = {r[1]:r[2:] for r in rows("prior.tsv")[1:]}
active = {r[0]:r[1:] for r in rows("active.psv")}
old = {r[0]:r[1:] for r in rows("retired.psv")}
receipts = {r[0]:r[1:] for r in rows("submitted.psv")}
revision = Path("revision.txt").read_text().strip()
keep = {"1914121","1914122","1915476","1915477","1915730"}
assert set(active)==set(mapping.values())|keep
assert set(old)==set(mapping)
for job in keep:
    assert active[job][1]=="PENDING"
assert deps(active["1915730"][3])==keep-{"1915730"}
for before,job,name,dep,mode,args,digest in replaced:
    original,olddep,oldmode,oldargs,_=parent[before]
    assert name==original and oldmode==mode
    assert args.split()==[mapping.get(a,a) for a in oldargs.split()]
    assert deps(dep)=={mapping.get(i,i) for i in deps(olddep)}
    assert old[before][0].startswith("CANCELLED") and old[before][1]=="00:00:00"
    fields=active[job]
    assert fields[:3]==[name,"PENDING","Dependency"],fields
    assert set(fields[3].split(","))=={f"afterok:{i}(unfulfilled)" for i in deps(dep)}
    assert receipts[job][:2]==[name,"PENDING"]
    submit=shlex.split(receipts[job][2])
    assert "--dependency="+dep in submit and "--kill-on-invalid-dep=yes" in submit
    i=submit.index(revision)
    assert submit[i+1:]==[mode,*args.split()]
    script=Path(submit[i-1])
    data=subprocess.check_output(["git","-C",str(repo),"show",revision+":provenance/tools/"+script.name])
    assert hashlib.sha256(data).hexdigest()==digest==spool[f"job-{job}.sbatch"]
    assert not deps(dep).intersection(mapping)
print(json.dumps(dict(preserved=sorted(keep),replaced_pending=len(mapping),zero_runtime=len(old),
                      controller_revision=revision,verified_script_arguments=len(receipts)), indent=2))
