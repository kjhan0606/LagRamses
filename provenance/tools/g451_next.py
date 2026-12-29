"""G451 continuation after both z=39 outputs, optionally with a single QUMOND stop."""
from pathlib import Path
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys

from g451_remap_restart import REFERENCE, RUNTIME, TRIAL, digest
from g451_resources import L_BINARY, eligible, verify_parent, read_accounting
from zoom_resume import prepare
from g451_window import split_times

BASE = Path("/gpfs/kjhan/RAR_QUMOND")
PARENTS = dict(l=1804895,q=1804893)
PAIR_REV = "e28956da4f30630836f4ca9cbc3857fec9f096e6"
GIB = 1024**3
TOOLS = Path(__file__).resolve().parent
DECKS = TOOLS.parent/"results/g451_z39_1804886"


def read(path):
    return json.loads(path.read_text())


def require(ok, why):
    if not ok:
        raise ValueError(why)


def assess(m, state, last, original, policy, candidate, costs, resources, split=False):
    """Only allow changes to the restart number, step cap and output epoch."""
    require(state["model"]==m and math.isclose(state["aexp"],1/40,rel_tol=1.e-11)
            and state==resources["latest"], "wrong or inconsistent z39 state")
    require(state["leaves"]>0 and state["checkpoint_bytes"]>0 and
            (state["particles"]>0 if m=="l" else state["particles"]==0)
            and all(state[k]==0 for k in ("active_stars","cumulative_births","sinks")),
            "review new particle, star or sink populations before continuing")
    start = last["start_step"]
    require(start < state["step"] <= start+512 and (m!="q" or start==621), "parent step")
    template = (DECKS/f"{m}_control.nml").read_text()
    expected = re.sub(r"(?m)^([ \t]*nstepmax=)\d+$",lambda x:x[1]+str(start+512),template)
    require(original==expected,"z39 deck differs from verified hydro control")
    target = expected.replace("nrestart=4\n","nrestart=5\n").replace(
        f"nstepmax={start+512}\n",f"nstepmax={state['step']+512}\n").replace(
        f"aout={1/40:.17g}\n",f"aout={1/30:.17g}\n")
    require(candidate==target and "nrestart=5\n" in candidate and
            f"aout={1/30:.17g}\n" in candidate,"unexpected change to z29 deck")
    require(policy["start_step"]==state["step"] and policy["start_aexp"]==state["aexp"]
            and policy["noutput"]==policy["expected_new_dumps"]==1
            and policy["expected_backups"]==0 and policy["periodic_steps"]==10**9
            and policy["scheduled_aout"]==1/30 and policy["estimated_dump_bytes"]==state["checkpoint_bytes"],
            "unexpected z29 output policy")
    segment = costs["segments"][-1]
    require(segment["job"]==PARENTS[m] and segment["end_step"]==state["step"]
            and segment["bytes"]==state["checkpoint_bytes"], "forecast uses another parent")
    a = costs["forecasts"]["z29"]
    b = resources["forecasts"]["z39_to_z29"]
    if split:
        require(m=="q","Only QUMOND may take the intermediate step")
        a,b=split_times(a,resources["forecasts"])
    for forecast in (() if split else (a,b)):
        require(forecast["target_a"]==1/30 and forecast["below_limits"]
                and 0<forecast["longest_hours"]<=forecast["stress_hours"]<46
                and set(forecast["windows"])=={"4","12"}
                and all(0<w["steps"]<=512 for w in forecast["windows"].values()),
                "check the measured rates and consider the intermediate epoch")
    peak = resources["maximum_GiB"]
    mem = 20 if m=="q" else (16 if eligible(peak,state) else 32)
    require(0<peak<mem and resources["standard_GiB_per_rank"]==(20 if m=="q" else 32),
            "rank memory exceeds allocation")
    return dict(parent=PARENTS[m], ranks=16 if m=="q" else 8, GiB_per_rank=mem,
                max_rank_GiB=peak, hours=max(a["longest_hours"],b["longest_hours"]),
                stress_hours=max(a["stress_hours"],b["stress_hours"]), steps_cap=512,
                output="00006", noutput=1, aout=1/30, z=29, foutput=10**9, fbackup=10**9,
                expected_backups=0, dump_bytes=state["checkpoint_bytes"],
                effective_sha256=hashlib.sha256(candidate.encode()).hexdigest())


def storage(plans, free, estimated):
    size = sum(p["dump_bytes"] for p in plans.values())
    require(set(plans)=={"q","l"} and size==estimated and free>2*size+8*GIB,
            "insufficient space for the pair or stale estimate")
    return dict(dump_pair_bytes=size,free_bytes=free)


def inspect(split=False):
    analysis = BASE/"analysis"
    budget = analysis/"g451_budget_1890337"
    memory = analysis/"g451_resources_1891436"
    pair = analysis/"g451_pair_update_1890199"
    mass = analysis/"zoom_mass_history_1804899"
    resources = read(memory/"resources.json")
    forecast = read(budget/"budget.json")
    require(forecast["mode"]=="z29" and forecast["wall_limit_s"]==46*3600, "bad interval")
    require(digest(TOOLS/"zoom_hydro_runtime.sh")==RUNTIME, "changed runtime")
    require(digest(BASE/"builds/peak_delta_build_1804913/ramses_final3d")==TRIAL, "changed remap binary")
    plans = {}
    paths = {m:BASE/"runs"/f"g451_z39_{m}_{j}" for m,j in PARENTS.items()}
    expected = "z39 "+" ".join(str(paths[m]/"output_00005/data_00005.h5") for m in ("l","q"))
    require(expected in (pair/"snapshots.txt").read_text().splitlines(),"wrong measured pair")
    for m,path in paths.items():
        require(digest(path/"ramses_final3d")== (REFERENCE if m=="q" else L_BINARY)
                and digest(path/"zoom_hydro_runtime.sh")==RUNTIME,"changed executable or runtime")
        state=read(path/"summary.json")
        require(state==read(mass/"z39"/m/"summary.json"), "mass measurement mismatch")
        out = Path.cwd()/m
        out.mkdir()
        try:
            os.chdir(out)
            policy = prepare(m,path,paths["q"]/"summary.json" if m=="l" else None,5,1/30)
        finally:
            os.chdir(out.parent)
        (out/"policy.json").write_text(json.dumps(policy,indent=2)+"\n")
        require((budget/m/"effective.nml").read_bytes()==(out/"effective.nml").read_bytes(),
                "candidate decks disagree")
        plans[m] = assess(m,state,read(path/"policy.json"),(path/"effective.nml").read_text(),
                          policy,(out/"effective.nml").read_text(),forecast["models"][m],resources[m],split and m=="q")
        plans[m]["verified_namelist"]=str(out/"effective.nml")
        if m=="l" and plans[m]["GiB_per_rank"]==16:
            verify_parent(path,read_accounting(memory/"rss.psv"))
    result = storage(plans,shutil.disk_usage(BASE/"runs").free,forecast["dump_pair_bytes"])
    if split:
        # The normal pair budget includes the final QUMOND dump.
        overall = result["dump_pair_bytes"]+plans["q"]["dump_bytes"]
        require(result["free_bytes"]>2*overall+8*GIB, "insufficient space for the extra dump")
        result["planned_bytes_including_midpoint"]=overall
        out=Path.cwd()/"mid"
        out.mkdir()
        try:
            os.chdir(out)
            policy=prepare("q",paths["q"],None,5,1/35)
        finally:
            os.chdir(out.parent)
        (out/"policy.json").write_text(json.dumps(policy,indent=2)+"\n")
        mid=(out/"effective.nml").read_text()
        target=(Path.cwd()/"q/effective.nml").read_text()
        require(mid==target.replace(f"aout={1/30:.17g}\n",f"aout={1/35:.17g}\n")
                and mid!=target and policy["scheduled_aout"]==1/35, "wrong intermediate deck")
        q=plans["q"]
        first,second=split_times(forecast["models"]["q"]["forecasts"]["z29"],resources["q"]["forecasts"])
        plans["mid"]=dict(q, verified_namelist=str(out/"effective.nml"),z=34,aout=1/35,
                          effective_sha256=hashlib.sha256(mid.encode()).hexdigest(),
                          hours=first["longest_hours"],stress_hours=first["stress_hours"])
        # The final deck can only be generated from the measured z34 step.
        q.pop("verified_namelist")
        q.pop("effective_sha256")
        q.update(parent="mid",output="00007",hours=second["longest_hours"],
                 stress_hours=second["stress_hours"],recheck_at_z34=True)
    return dict(models=plans, **result)


def command(m,plan,revision,owner,ids):
    opts=["sbatch","--parsable","--kill-on-invalid-dep=yes","--partition=normal"]
    split="mid" in plan["models"]
    if m=="kin":
        return opts+["--dependency=afterok:"+":".join([owner,ids["q"],ids["l"]]),
                     "--job-name=rar-g451-z29-kin",str(TOOLS/"g451_pair_update.sbatch"),
                     revision,"z29","1890199",PAIR_REV,ids["l"],ids["q"]]+([ids["mid"]] if split else [])
    row=plan["models"][m]
    if split and m in ("mid","q"):
        first = m=="mid"
        parents = owner if first else owner+":"+ids["mid"]
        return opts+[f"--dependency=afterok:{parents}","--job-name=rar-g451-z34-q" if first else "--job-name=rar-g451-z29-q",
                     "--ntasks=16","--mem-per-cpu=20G","--time=46:00:00",str(TOOLS/"g451_resume.sbatch"),
                     revision,"g451","--to-z34" if first else "--from-z34",
                     str(PARENTS["q"]) if first else ids["mid"],"q"]
    return opts+[f"--dependency=afterok:{owner}",f"--job-name=rar-g451-z29-{m}",
                 f"--ntasks={row['ranks']}",f"--mem-per-cpu={row['GiB_per_rank']}G",
                 "--time=46:00:00",str(TOOLS/"g451_resume.sbatch"),revision,
                 "g451","--from-z39",str(PARENTS[m]),m,
                 "--remap" if m=="q" else str(PARENTS["q"])]


def no_duplicate(queue,runs):
    require(not re.search(r"rar-g451-z(29|34)|g451_z(29|34)_[lq]|g451_resume.sbatch.*g451 --(from-z39|to-z34)",queue),
            "an existing continuation is queued")
    for prefix in ("g451_z29_","g451_z34_"):
        require(not any(runs.glob(prefix+"*")), "a continuation already has a run directory")


def dispatch(plan, revision, owner, claim, submit):
    # Both integrations depend on this job succeeding. An incomplete graph
    # cannot start even if submission of the second or third job fails.
    claim.mkdir()
    (claim/"owner").write_text(owner+"\n")
    ids={}
    order=("mid","q","l","kin") if "mid" in plan["models"] else ("q","l","kin")
    for m in order:
        args=command(m,plan,revision,owner,ids)
        job=submit(args).strip()
        require(job.isdigit() and job not in ids.values() and job!=owner,"ambiguous child ID")
        ids[m]=job
        item=dict(id=job,argv=args)
        if m!="kin":
            item["namelist"]=str(BASE/"runs"/(f"g451_z34_q_{job}" if m=="mid" else f"g451_z29_{m}_{job}")/"effective.nml")
        with (claim/"children.jsonl").open("a") as handle:
            handle.write(json.dumps(item)+"\n")
        print(json.dumps(item),flush=True)
    return ids


def main(revision,mode):
    owner=os.environ["SLURM_JOB_ID"]
    require(owner.isdigit() and re.fullmatch("[a-f0-9]{40}",revision),"invalid submission identity")
    require(mode in ("direct","split"),"unknown mode")
    plan=inspect(split=mode=="split")
    text=json.dumps(plan,indent=2,allow_nan=False)
    Path("plan.json").write_text(text+"\n")
    print(text,flush=True)
    user=os.environ["USER"]
    queue=subprocess.check_output(["squeue","-h","-u",user,"-o","%i %j %o"],text=True)
    no_duplicate(queue,BASE/"runs")
    # Do not propagate the small analysis job's Slurm resource options.
    env={k:v for k,v in os.environ.items() if not k.startswith(("SBATCH_","SLURM_","SLURMD_"))}
    def submit(args):
        return subprocess.check_output(args,env=env,text=True)
    lock=BASE/"analysis/g451_direct_1804893_1804895"
    ids=dispatch(plan,revision,owner,lock,submit)
    Path("children.jsonl").write_bytes((lock/"children.jsonl").read_bytes())
    for model,j in ids.items():
        script = "g451_pair_update.sbatch" if model=="kin" else "g451_resume.sbatch"
        live=subprocess.check_output(["scontrol","write","batch_script",j,"-"])
        require(live==(TOOLS/script).read_bytes(),"stored script mismatch")


if __name__=="__main__":
    main(sys.argv[1],sys.argv[2])
