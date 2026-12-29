"""G451 restart resources. Run on Grammar with Slurm accounting in KiB."""
import csv
import json
import math
from pathlib import Path
import sys

JOBS = {"l":[1801900,1802556,1804770,1804836,1804895],
        "q":[1801899,1802555,1804769,1804835,1804893]}
MODELS = {"l":(8,32),"q":(16,20)}
L_BINARY = "7aadcfd06a9c0c3928763db5bfb29e25ab0ff6dd71f44849476b85be247e2104"


def read_accounting(path):
    with Path(path).open() as stream:
        records = list(csv.DictReader(stream,delimiter="|"))
    table = {r["JobID"]:r for r in records}
    if len(table)!=len(records):
        raise ValueError("Ambiguous Slurm job history")
    return table


def peak(records,model,jobs):
    """MaxRSS is a maximum over ranks at accounting samples, not node usage."""
    ranks,gb = MODELS[model]
    peaks = {}
    for job in jobs:
        jobid = str(job)
        main,mpi = records[jobid],records[jobid+".0"]
        for r in (main,mpi):
            if (r["State"]!="COMPLETED" or r["ExitCode"]!="0:0" or
                int(r["AllocCPUS"])!=ranks or int(r["ElapsedRaw"])<=0):
                raise ValueError("Incomplete or unexpected run "+jobid)
        if (mpi["NTasks"]!=str(ranks) or not mpi["MaxRSS"].endswith("K")
                or main["ReqMem"]!=str(gb*ranks*1024**2)+"K"):
            raise ValueError("Missing or mismatched MPI accounting "+jobid)
        kib = int(mpi["MaxRSS"][:-1])
        if not 0<kib<gb*1024**2:
            raise ValueError("Invalid rank peak "+jobid)
        peaks[jobid]=kib
    return dict(rank_peak_KiB=peaks,maximum_GiB=max(peaks.values())/1024**2)


def eligible(peak_gib,parent):
    """Allow 16 GiB only while twice the largest rank plus 2 GiB fits."""
    return (0 < peak_gib and 2*peak_gib+2 <= 16 and parent["model"]=="l"
            and parent["active_stars"]==parent["cumulative_births"]==parent["sinks"]==0
            and parent["particles"]>0 and parent["leaves"]>0)


def verify_parent(path,records):
    import hashlib
    if path.name!="g451_z39_l_1804895":
        raise ValueError("Memory adjustment only applies to the original G451 LCDM z39 parent")
    summary = json.loads((path/"summary.json").read_text())
    stats = peak(records,"l",JOBS["l"])
    if (not eligible(stats["maximum_GiB"],summary) or
        not math.isclose(summary["aexp"],1/40,rel_tol=1e-11) or
        hashlib.sha256((path/"ramses_final3d").read_bytes()).hexdigest()!=L_BINARY):
        raise ValueError("Keep the standard memory request and review the parent")
    return dict(**stats,parent=str(path),ranks=8,GiB_per_rank=16)


def forecast(mode,records):
    from g451_budget import RUNS, project, series
    root = Path("/gpfs/kjhan/RAR_QUMOND/runs")
    report = {}
    for model,column in (("l",3),("q",4)):
        ids = JOBS[model]
        if mode=="history":
            ids = ids[:3 if model=="l" else 4]
        stats = peak(records,model,ids)
        past, ratios = [], []
        for entry in RUNS:
            stage,number,marker = entry[:3]
            job = entry[column]
            if job not in ids:
                continue
            directory = root/f"g451_{stage}_{model}_{job}"
            state = json.loads((directory/"summary.json").read_text())
            assert (directory/"COMPLETE").read_text().strip()==f"G451_{marker}_VERIFIED {model}"
            bill = dict(records[str(job)],JobIDRaw=str(job))
            row = series(directory,model,number,bill)
            if past:
                assert row[0]["start_step"]==past[-1][0]["end_step"]
                assert math.isclose(row[0]["start_a"],past[-1][0]["a"],rel_tol=1e-11)
                previous = project(past,model,row[0]["a"])
                ratios.append(row[0]["elapsed_s"]/3600/previous["longest_hours"])
            past.append(row)
        factor = max(1.,*ratios)
        def segment(start,end):
            # Hypothetical start at the requested epoch. Reuse the measured
            # recent steps, never an extrapolated cost or a shortened final step.
            assert start >= past[-1][0]["a"]-1.e-12
            clone = past[:-1]+[(dict(past[-1][0],a=start),*past[-1][1:])]
            return project(clone,model,end,factor)
        estimates = {"z39_to_z29":segment(1/40,1/30),
                     "z39_to_z34":segment(1/40,1/35),
                     "z34_to_z29":segment(1/35,1/30)}
        if mode=="history":
            matched = json.loads((root/"g451_step621_q_1804835/summary.json").read_text())["aexp"]
            estimates["matched_to_z39"] = segment(matched,1/40)
            if model=="l":
                estimates["to_matched"] = project(past,model,matched,factor)
        else:
            assert math.isclose(past[-1][0]["a"],1/40,rel_tol=1e-11)
        stats["latest"] = state
        stats["forecasts"] = estimates
        stats["standard_GiB_per_rank"] = MODELS[model][1]
        if model=="l":
            stats["meets_memory_rule_so_far"] = eligible(stats["maximum_GiB"],state)
            if mode=="z39" and stats["meets_memory_rule_so_far"]:
                stats["reduced"] = verify_parent(directory,records)
        report[model]=stats
    return report


if __name__=="__main__":
    mode = sys.argv[1]
    table = read_accounting("rss.psv")
    if mode=="verify":
        result = verify_parent(Path(sys.argv[2]),table)
    elif mode in ("history","z39"):
        result = forecast(mode,table)
    else:
        raise ValueError(mode)
    print(json.dumps(result,indent=2,allow_nan=False))
