"""Replay Slurm's G451 submission lines through the pinned z=39 dispatcher, offline."""
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = Path("/gpfs/kjhan/RAR_QUMOND")
Q, OWNER, OBS = "1913546", "1922515", "1922519"
PREV = HERE.parent/"g451_q29_advance_1913546"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def git(pin, path):
    return subprocess.check_output(["git","-C",str(ROOT),"show",pin+":"+path])


def replay(tmp):
    lines = dict(line.split("|",1) for line in (HERE/"argv.psv").read_text().splitlines())
    q, pair, observer = (shlex.split(lines[k]) for k in (Q,OWNER,OBS))
    pin = pair[-7]
    assert pair[-6:] == ["z39","1913267","1910324","1890162","fde0fee293469be4982a24d99b1214a50b88779d",Q]
    assert observer[-2:] == [pin,OWNER] and "--dependency=afterok:"+OWNER in observer
    assert "--dependency=afterok:1913267" in pair
    stored = {n:h for h,n in (s.split() for s in (HERE/"slurm.sha256").read_text().splitlines())}
    for job, args, pos in [(Q,q,-8),(OWNER,pair,-8),(OBS,observer,-3)]:
        source = git(args[pos+1],"provenance/tools/"+Path(args[pos]).name)
        assert hashlib.sha256(source).hexdigest() == stored[job+".sbatch"]
    # Use only the files that the submitted forward worker stages.
    script = git(pin,"provenance/tools/g451_forward.sbatch").decode()
    modules = script.split("for name in ",1)[1].split(";do",1)[0].replace("\\\n"," ").split()
    for mod in modules+["g451_z29_rotation"]:
        (tmp/(mod+".py")).write_bytes(git(pin,"provenance/tools/"+mod+".py"))
    for mod in ("check_qumond_cosmo_step","check_grafic_zoom_reader"):
        (tmp/(mod+".py")).write_bytes(git(pin,"tests/"+mod+".py"))
    sys.path.insert(0,str(tmp))
    import g451_forward as forward
    from g451_z29_rotation import next_pair

    probe = BASE/"runs/g451_z29_check_q_1913486"
    parent = BASE/"runs/g451_z39_q_1910324"
    prior = BASE/"analysis/g451_pair_update_1890162"
    for folder, marker, rev, manifests in [
            (probe,"G451_Q39_FIXED_RESTART_VERIFIED",q[-7],["inputs","logs","artifacts"]),
            (prior,"G451_PAIR_VERIFIED step621",pair[-2],["artifacts","sources"])]:
        assert (folder/"COMPLETE").read_text().strip()==marker
        assert (folder/"revision.txt").read_text().strip()==rev
        subprocess.run(["sha256sum","--strict","--status","-c",*[m+".sha256" for m in manifests]],
                       cwd=folder,check=True)
    checkpoint = "output_00005/data_00005.h5"
    assert (probe/checkpoint).samefile(parent/checkpoint)
    assert q[-1]=="1913486" and digest(PREV/"effective.nml")==q[-2]==(probe/"planned.sha256").read_text().strip()
    policy = json.loads((PREV/"policy.json").read_text())
    assert policy["binary_sha256"]==digest(Path(policy["read_with"]))==digest(probe/"ramses_final3d")
    original = (parent/"effective.nml").read_text()
    for key,old,new in [("nrestart",4,5),("nstepmax",1133,1291),
                         ("aout",format(1/40,".17g"),format(1/30,".17g"))]:
        original = forward.restart.replace(original,key,old,new)
    assert original==(PREV/"effective.nml").read_text()
    args = {"policy":policy,"effective_sha256":q[-2]}
    models = {"q":args,"l":dict(policy=dict(reader_ranks=32,input_number=5,scheduled_aout=1/30),
                                effective_sha256="a"*64,resources=dict(expected_hours=7,stress_hours=7))}
    runs = {}
    with patch.object(forward.subprocess,"check_output",return_value=lines[Q]+"\n") as accounting:
        for status in ("PENDING","RUNNING","COMPLETING"):
            reused,advance = forward.checked_advance(Q,parent,args,{"State":status})
            assert reused==Q
            accounting.assert_called_with(["sacct","-nPX","-j",Q,"-o","SubmitLine%2048"],text=True)
            runs[status] = advance
        try:
            forward.checked_advance(Q,parent,args|{"effective_sha256":"b"*64},{"State":"RUNNING"})
        except ValueError as e:
            assert str(e)=="different queued QUMOND input"
        else:
            raise AssertionError("Changed deck accepted")

    # Emulate only the state after the real completed-checkpoint verification.
    # No z=29 data or successful run is assumed.
    receipt = tmp/("g451_z29_q_"+Q)/"checkpoint.sha256"
    receipt.parent.mkdir()
    receipt.write_text("synthetic receipt for the completed branch\n")
    runs["COMPLETED"] = dict(job=Q,state="COMPLETED",reused=True,checkpoint_manifest_sha256=digest(receipt))
    result = {}
    for state,advance in runs.items():
        plan = dict(source_z=39,paired_analysis=OWNER,parents=dict(l=pair[-5],q=pair[-4]),
                    models=models,mode="--same-z39",qumond_advance=advance)
        roleids = iter(str(n) for n in range(101,110))
        claim = tmp/state
        with patch.object(forward,"RUNS",tmp), redirect_stdout(io.StringIO()):
            ids = forward.dispatch(pin,OWNER,39,plan["parents"],OWNER,pin,plan,claim,
                                   lambda argv:next(roleids),reused_q=Q)
        rows = [json.loads(s) for s in (claim/"children.jsonl").read_text().splitlines()]
        assert ids["q"]==Q and next_pair(plan,ids,rows,OWNER,pin)==ids["pair"]
        hydro = [r["role"] for r in rows if any(v.endswith("g451_resume.sbatch") for v in r.get("argv",[]))]
        assert hydro==["l"]
        dep, = [a for r in rows if r["role"]=="pair" for a in r["argv"] if a.startswith("--dependency=")]
        assert dep=="--dependency=afterok:"+OWNER+":101"+(":"+Q if state!="COMPLETED" else "")
        result[state]=dict(new_hydro=hydro,reused=Q,waits_for_q_job=state!="COMPLETED",
                           observer_matches_pair=True)
    return dict(controller=OWNER,revision=pin,probe=probe.name,q_deck_sha256=q[-2],
                changed_deck_rejected=True,simulated_dispatch=result)


if __name__=="__main__":
    assert __debug__
    with TemporaryDirectory() as folder:
        print(json.dumps(replay(Path(folder)),indent=2))
