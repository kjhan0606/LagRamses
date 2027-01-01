"""Replay G451 scheduling decisions from archived Slurm times. No solver or submission."""
import hashlib
import json
import math
from pathlib import Path
import shutil
import statistics
import sys
import tempfile
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"g451_z71_rehearsal_1919917"))
from rehearse import BASE, DECKS, FIRST, JOBS, REV, stage

PHASES = [("resume", "z71", ("1802556","1802555")),
          ("extend", "z59", ("1804770","1804769")),
          ("step621", "z49", ("1804836","1804835"))]


def prior(root, planner, table):
    from g451_budget import completed_updates
    rows = {}
    stats = {}
    for phase, label, jobs in PHASES:
        for model, job in zip("lq", jobs):
            folder = BASE/"runs"/f"g451_{phase}_{model}_{job}"
            assert (folder/"COMPLETE").is_file() and not (folder/"FAILED").exists()
            archive = root/folder.relative_to(BASE)
            archive.mkdir()
            shutil.copyfile(folder/"summary.json", archive/"summary.json")
            policy = planner.read(folder/"policy.json")
            saved = planner.read(archive/"summary.json")
            assert saved["model"]==model and planner.matches(saved["aexp"],planner.EPOCHS[label])
            info = planner.mpi_accounting(table,job,planner.L12[model][2])
            log = (folder/"rank_0.log").read_bytes()
            digest = hashlib.sha256(log).hexdigest()
            assert digest+"  rank_0.log" in (folder/"logs.sha256").read_text().splitlines()
            lines = log.splitlines(keepends=True)
            updates = [u for u in completed_updates(lines,model) if u[0]<=saved["step"]]
            assert [u[0] for u in updates]==list(range(policy["start_step"]+1,saved["step"]+1))
            assert planner.matches(updates[-1][1],saved["aexp"]) and updates[-1][2]<=info["elapsed_s"]
            rows[model,label]=(job,updates,info["elapsed_s"])
            item = stats[job]=dict(log_sha256=digest,model=model,phase=label,updates=len(updates),
                                    mpi_seconds=info["elapsed_s"])
            if model=="q":
                changes=[int(line.split()[1]) for line in lines if b'RAR_QUMOND_MPI_REGRID_V1 ' in line]
                changes=[i for i in changes if policy["start_step"]<=i<saved["step"]]
                assert len(changes)==len(set(changes))
                item["regrids"]=len(changes)
                item["first_regrid_step"]=min(changes,default=None)
                for changed in [False,True]:
                    times = [u[2]-prev[2] for prev,u in zip(updates,updates[1:])
                             if ((u[0]-1) in changes)==changed]
                    item["changed" if changed else "unchanged"]=dict(
                        n=len(times),median_s=statistics.median(times) if times else None)
    return rows,stats


def setup(root, planner, table):
    caps = BASE/"initial_conditions/g451_reader_inputs_1914681/capacity.json"
    dest = root/caps.relative_to(BASE)
    dest.parent.mkdir(parents=True)
    shutil.copyfile(caps,dest)
    original = planner.read(FIRST)["models"]
    for model, job in JOBS.items():
        archive = BASE/f"runs/g451_epoch_{model}_{planner.L12[model][1]}/summary.json"
        file = root/archive.relative_to(BASE)
        file.parent.mkdir(parents=True)
        shutil.copyfile(archive,file)
        data = original[model]
        parent = root/f"runs/g451_l13_epoch_{model}_{job}"
        parent.mkdir()
        shutil.copyfile(caps,parent/"capacity.json")
        shutil.copyfile(DECKS/f"{model}.preview.nml",parent/"effective.nml")
        state=dict(model=model, step=data["estimated_steps"], aexp=data["aout"],
                   checkpoint_bytes=data["estimated_dump_bytes"])
        (parent/"summary.json").write_text(json.dumps(state))
        n = data["requested_ranks"]
        table[job]=table[job+".0"]=dict(AllocCPUS=n,NTasks=str(n),State="COMPLETED",ExitCode="0:0",
            MaxRSS=str(math.ceil(data["first_step"]["peak_rank_gib"]*2**20))+"K",
            ElapsedRaw=math.ceil(3600*data["estimated_hours"]))


def replay(root, planner, table, rows, report, label, number, factor):
    assert report["output_label"]==label
    ids = []
    for model in "lq":
        arm = report["models"][model]
        job, ticks, elapsed = rows[model,label]
        assert (arm["output_number"]==number and arm["dumps"]==1 and arm["backups"]==0
                and planner.matches(arm["scheduled_aout"],ticks[-1][1]))
        fake = str(100*number+len(ids)+1)
        ids.append(fake)
        directory = root/f"runs/g451_l13_{label}_{model}_{fake}"
        directory.mkdir()
        (directory/"policy.json").write_text(json.dumps(arm))
        deck = (root/f"{model}.nml").read_text()
        (directory/"effective.nml").write_text(deck)
        start = arm["start_step"]
        assert ticks[0][0]==start+1 and ticks[-1][0]<=arm["nstepmax"]
        end = ticks[-1][0]
        summary = dict(model=model, step=end, aexp=ticks[-1][1], active_stars=0, sinks=0,
                       checkpoint_bytes=arm["estimated_dump_bytes"])
        (directory/"summary.json").write_text(json.dumps(summary))
        output = directory/f"output_{number:05d}"
        output.mkdir()
        # Only the timing reader checks this stub. No HDF5 I/O.
        (output/f"data_{number:05d}.h5").write_bytes(b"fixture")
        header=dict(ncpu=arm["ranks"],nstep_coarse=end,aexp=ticks[-1][1],omega_k=0,
                    omega_m=planner.setting(deck,"omega_m"),omega_l=planner.setting(deck,"omega_l"))
        (output/f"info_{number:05d}.txt").write_text("".join(f"{k} = {v}\n" for k,v in header.items()))
        key = "after_cooling" if model=="l" else "after_native_birth"
        with (directory/"rank_0.log").open("w") as log:
            for step,a,t in ticks:
                print(f" RAR_GLOBAL_INVENTORY_V1{key} {step-1} {a:.17g}",file=log)
                print(f"Total running time: {t*factor[model]:.6f} s",file=log)
        table[fake]=table[fake+".0"]=dict(table[JOBS[model]],ElapsedRaw=math.ceil(elapsed*factor[model]))
    return ids


def segmented(root, planner, table, rows, initial, scale):
    """Stress the actual planner with the measured order of fast and slow steps."""
    import bisect
    low={}
    for m in "lq":
        samples=[]
        for label in ("z59","z49"):
            job,ticks,elapsed=rows[m,label]
            log=BASE/"runs"/f"g451_{'extend' if label=='z59' else 'step621'}_{m}_{job}"/"rank_0.log"
            changed={int(line.split()[1]) for line in log.read_bytes().splitlines()
                     if b"RAR_QUMOND_MPI_REGRID_V1 " in line}
            prev=0.
            for j,a,t in ticks:
                samples.append((a,t-prev,j-1 in changed))
                prev=t
        low[m]=samples
    legs=[]
    plan=initial
    for number in range(3,16):
        label=plan["output_label"]
        assert plan["ready"] and label in ("z49-part","z49")
        arm=plan["models"]
        assert arm["l"]["scheduled_aout"]==arm["q"]["scheduled_aout"]
        target=arm["q"]["scheduled_aout"]
        case=dict(label=label,output=number,a=target,z=1/target-1,estimated_bytes=0,models={})
        pairs={}
        flags={}
        for m,entry in arm.items():
            assert entry["dumps"]==entry["noutput"]==1 and entry["backups"]==0
            assert entry["requested_hours"]<=46 and entry["output_number"]==number
            case["estimated_bytes"]+=entry["estimated_dump_bytes"]
            begin=entry["start_aexp"]
            axis=[row[0] for row in low[m]]
            i=bisect.bisect_right(axis,begin+1.e-13)
            j=bisect.bisect_left(axis,target-1.e-13)
            # Charge a whole update on either side of a split and allow
            # the largest observed first-step and end overheads per leg.
            ticks=[]
            tt=0.
            flags[m]=[]
            for k,(a,cost,change) in enumerate(low[m][i:j+1]):
                step=entry["start_step"]+k+1
                if k==0:
                    cost=max(cost,max(rows[m,t][1][0][2] for t in ("z59","z49")))
                tt+=cost
                ticks.append((step,target if i+k==j else a,tt))
                if change:
                    flags[m].append(step-1)
            tt+=max(rows[m,t][2]-rows[m,t][1][-1][2] for t in ("z59","z49"))
            pairs[m,label]=("fixture",ticks,tt)
            h=tt*scale[m]/3600
            case["models"][m]=dict(replay_h=h,requested_h=entry["requested_hours"],
                                   updates=len(ticks),regrids=len(flags[m]))
            assert h < entry["requested_hours"] and ticks[-1][0]<=entry["nstepmax"], case
        legs.append(case)
        ids=replay(root,planner,table,pairs,plan,label,number,scale)
        log=root/f"runs/g451_l13_{label}_q_{ids[1]}/rank_0.log"
        with log.open("a") as handle:
            for n in flags["q"]:
                print(" RAR_QUMOND_MPI_REGRID_V1",n,-60.,file=handle)
        if label=="z49":
            assert planner.matches(target,planner.EPOCHS["z49"])
            for m,job in zip("lq",ids):
                out,chain=planner.history(root/"runs",label,m,job)
                assert out==number and len(chain)==number
            return legs
        plan=planner.fixed_epoch(root,"1914681",*ids,table,root,destination="z49-continue")
    raise RuntimeError("Did not reach the common z49 output")


def main():
    assert __debug__ and json.loads((BASE/"project_identity.json").read_text())["source_root"]==str(HERE.parents[4])
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        stage(root)
        updated=len(sys.argv)>1 and sys.argv[1]=="revised"
        if updated:
            for name in ("g451_l13_restart.py","g451_population.py"):
                shutil.copyfile(HERE.parents[1]/"tools"/name,root/name)
        import g451_l13_restart as planner
        table=planner.read_accounting(HERE.parent/"g451_z71_rehearsal_1919917/l12.psv")
        table.update(planner.read_accounting(HERE/"later.psv"))
        setup(root,planner,table)
        rows,stats=prior(root,planner,table)
        reader=planner.measured_series
        def stub(path,model,number,bill,state,*args):
            return reader(path,model,number,bill,dict(state,checkpoint_bytes=len(b"fixture")),*args)
        with (patch.object(planner,"check_snapshot",return_value={"max_particles_per_rank":0}),
              patch.object(planner.shutil,"disk_usage",return_value=type("Disk",(),{"free":2**50})),
              patch.object(planner,"measured_series",side_effect=stub)):
            plan=planner.plan(root,"1914681",*JOBS.values(),table,root)
            assert plan["ready"] and plan["output_label"]=="z71"
            scale={m:plan["models"][m]["estimated_hours"]*3600/rows[m,"z71"][2] for m in "lq"}
            ids=replay(root,planner,table,rows,plan,"z71",2,scale)
            full=planner.fixed_epoch(root,"1914681",*ids,table,root,destination="z49")
            if updated:
                legs=segmented(root,planner,table,rows,full,scale)
                result=dict(legs=legs,total_estimated_bytes=sum(item["estimated_bytes"] for item in legs),
                            source_sha256=hashlib.sha256((root/"g451_l13_restart.py").read_bytes()).hexdigest())
                print(json.dumps(result,indent=2,allow_nan=False))
                return
            assert not full["ready"] and full["output_label"]=="z49"
            mid=planner.fixed_epoch(root,"1914681",*ids,table,root,destination="z59")
            assert mid["ready"] and mid["output_label"]=="z59"
            def compare(plan,phase):
                result={}
                for m,p in plan["models"].items():
                    elapsed=rows[m,phase][2]
                    cost=elapsed*scale[m]/3600
                    result[m]=dict(estimate_h=p["estimated_hours"],requested_h=p["requested_hours"],
                                   replay_h=cost,overrun_h=max(0.,cost-p["requested_hours"]),
                                   break_even_z71_mpi_h=p["requested_hours"]*rows[m,"z71"][2]/elapsed)
                return result
            # If a job would time out, its successor is only a counterfactual.
            ids=replay(root,planner,table,rows,mid,"z59",3,scale)
            tail=planner.fixed_epoch(root,"1914681",*ids,table,root,destination="z49-tail")
            result=dict(pinned_revision=REV,measured_l12=stats,scale=scale,
                        direct_z49_request_h={m:v["requested_hours"] for m,v in full["models"].items()},
                        z59=compare(mid,"z59"),tail_after_hypothetical_z59=tail["output_label"],
                        next_a=tail["models"]["q"]["scheduled_aout"],
                        hypothetical_z49_mpi_h={m:rows[m,"z49"][2]*scale[m]/3600 for m in "lq"})
            print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
