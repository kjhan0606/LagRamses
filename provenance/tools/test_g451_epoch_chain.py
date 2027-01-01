"""Test post-processing with synthetic models and a recording scheduler."""
from contextlib import redirect_stdout
import io
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from threading import Barrier
import unittest
from unittest.mock import patch

import g451_forward as forward
from g451_pair_update import by_model
from g451_z29_rotation import next_pair

REV = "a"*40
HERE = Path(__file__).resolve().parent


class TestSeries(unittest.TestCase):
    def test_readers(self):
        paths = {"l":1, "q":2}
        sync = Barrier(2, timeout=5)
        def visit(m,path):
            sync.wait()
            return m, path
        with patch.dict(os.environ, G451_PAIR_WORKERS="2", SLURM_CPUS_PER_TASK="2"):
            self.assertEqual(list(by_model(paths, visit).values()), list(paths.items()))
            with self.assertRaises(ZeroDivisionError):
                by_model(paths, lambda m,p: p/(m=="l"))
            with self.assertRaises(ValueError):
                by_model({"l":1}, visit)
            os.environ["SLURM_CPUS_PER_TASK"] = "1"
            with self.assertRaises(ValueError):
                by_model(paths, visit)

    def test_schedule(self):
        for i, z in enumerate((39,29,24,19,14,9,7,4,3,2,1)):
            with self.subTest(z=z), TemporaryDirectory() as d, redirect_stdout(io.StringIO()):
                owner = "101"
                parents = {"l":"1913267","q":"1910324"}
                models = {m:dict(policy=dict(reader_ranks=n, input_number=i+5,
                                  scheduled_aout=1/(1+forward.TARGETS[z])), effective_sha256="b"*64,
                                  resources=dict(expected_hours=6., stress_hours=9.))
                          for m,n in zip("lq",(32,64))}
                plan = dict(models=models, source_z=z, mode=f"--same-z{z}", parents=parents,
                            paired_analysis=owner, analysis_execution="paired_epoch_chain")
                claim = Path(d)/"jobs"
                commands = []
                def send(args):
                    commands.append(args)
                    return str(210+len(commands))
                jobs = forward.dispatch(REV, owner, z, parents, owner, REV, plan, claim, send,
                                        reused_q="1913546" if z==39 else None, chain=True)
                self.assertEqual(set(jobs), {"l","q","pair"})
                self.assertEqual(len(commands), 2 if z==39 else 3)
                for cmd in commands:
                    self.assertIn("--partition=normal,normal1,normal2",cmd)
                    self.assertFalse(any(opt.startswith(("--nodes", "--exclusive")) for opt in cmd))
                for cmd in commands[:-1]:
                    self.assertIn("--dependency=afterok:101",cmd)
                    self.assertIn(f"--same-z{z}",cmd)
                self.assertIn(f"--dependency=afterok:101:{jobs['l']}:{jobs['q']}", commands[-1])
                tail = [REV, f"z{forward.TARGETS[z]}",owner,REV,jobs["l"],jobs["q"]]
                if z!=39:
                    tail += [parents["l"],parents["q"],f"{i+5:05d}"]
                self.assertEqual(commands[-1][-len(tail):],tail)
                self.assertEqual(Path(commands[-1][-len(tail)-1]).name,"g451_epoch_chain.sbatch")
                if z==39:
                    rows = [json.loads(x) for x in (claim/"children.jsonl").read_text().splitlines()]
                    self.assertEqual(next_pair(plan,jobs,rows,owner,REV),jobs["pair"])
                    del plan["analysis_execution"]
                    with self.assertRaises(ValueError):
                        next_pair(plan,jobs,rows,owner,REV)

    def test_local_identity(self):
        with TemporaryDirectory() as d, patch.object(forward,"ANALYSIS",Path(d)):
            src = Path(d)/"g451_epoch_chain_47"
            src.mkdir()
            (src/"binding.txt").write_text(f"{REV} z19 47 21 22\n")
            (src/"job.sbatch").write_bytes((HERE/"g451_epoch_chain.sbatch").read_bytes())
            def check(q="22", evidence=("47","47")):
                return forward.local_epoch("47",REV,19,"21",q,"47",REV,evidence)
            self.assertTrue(check())
            with self.assertRaises(ValueError):
                check(q="23")
            with self.assertRaises(ValueError):
                check(evidence=("47","99"))
            (src/"job.sbatch").write_text("different")
            with self.assertRaises(ValueError):
                check()

    def test_controller(self):
        """Run main through its job-ID and manifest checks with a fake backend."""
        from contextlib import chdir
        for source in (29,24,19,14,9,7,4,3,2,1):
            with self.subTest(source=source), TemporaryDirectory() as d, chdir(d), \
                 patch.object(forward,"ANALYSIS",Path(d)), patch.object(forward,"RUNS",Path(d)), \
                 patch.dict(os.environ, SLURM_JOB_ID="47", USER="test"), redirect_stdout(io.StringIO()):
                root = Path(d)/"g451_epoch_chain_47"
                root.mkdir()
                (root/"binding.txt").write_text(f"{REV} z{source} 47 21 22\n")
                (root/"job.sbatch").write_bytes((HERE/"g451_epoch_chain.sbatch").read_bytes())
                review = ("47","47") if source in (19,14,9,7,4,3,2,1) else ()
                stages = {}
                def submit(cmd, **kw):
                    if cmd[0]=="squeue":
                        return ""
                    if cmd[0]=="sbatch":
                        script, = (Path(s) for s in cmd if s.endswith(".sbatch"))
                        job = str(100+len(stages))
                        stages[job] = script
                        return job
                    self.assertEqual(cmd[0:3],["scontrol","write","batch_script"])
                    return stages[cmd[3]].read_bytes()
                def plan(*args):
                    base = dict(input_number=6, expected_new_dumps=1, noutput=1, estimated_dump_bytes=1,
                                expected_backups=0, periodic_steps=10**9, fbackup=10**9,
                                scheduled_aout=1/(1+forward.TARGETS[source]))
                    return dict(mode=f"--same-z{source}", models={
                        m:dict(policy=dict(base,reader_ranks=n), effective_sha256="b"*64,
                               resources=dict(expected_hours=5., stress_hours=7.)) for m,n in zip("lq",(32,64))})
                with patch.object(forward,"pair_paths",return_value={}), \
                     patch.object(forward,"review_rotation",return_value={"decision":"continue_hydro"}), \
                     patch.object(forward.scheduler,"accounting",return_value={}), \
                     patch.object(forward,"plan_next",side_effect=plan), \
                     patch.object(forward.subprocess,"check_output",side_effect=submit):
                    forward.main(REV,str(source),"21","22","47",REV,*review)
                self.assertEqual([p.name for p in stages.values()],
                                 ["g451_resume.sbatch"]*2+["g451_epoch_chain.sbatch"])
                self.assertEqual(json.loads(Path("jobs.json").read_text())["pair"],"102")

    def run_shell(self, stage, fail="", corrupt=""):
        # Use stub workers and local paths. Keep the Bash exit and file checks.
        with TemporaryDirectory() as d:
            root = Path(d)
            (root/"analysis").mkdir()
            (root/"project_identity.json").write_text('{"source_root": "/home/kjhan/BackUP/rar"}')
            job = root/"g451_epoch_chain.sbatch"
            original = (HERE/job.name).read_text().splitlines()
            job.write_text("\n".join("base="+str(root) if line.startswith("base=") else
                                    'show(){ cat "$base/$1"; }' if line.startswith("show()") else line
                                    for line in original)+"\n")
            for role in ("pair_update","rar_epoch","resolution","forward"):
                script = root/f"g451_{role}.sbatch"
                script.write_text('set -euo pipefail\n'+f'name={role}\n'+r"""dir=$ROOT/analysis/g451_$name"_"$SLURM_JOB_ID
mkdir "$dir"
cd "$dir"
echo "$name $*" >>"$ROOT/visited"
test "$name" != "$FAIL" || exit 9
cp "$0" job.sbatch
echo "$1" >revision.txt
case $name in
    pair_update) test "$G451_PAIR_WORKERS" = 2; echo "G451_PAIR_VERIFIED $2" ;;
    rar_epoch) echo "G451_RAR_EPOCH_VERIFIED $STAGE" ;;
    resolution) echo "G451_RESOLUTION_VERIFIED $2" ;;
    forward) if [[ $STAGE == z0 ]]; then echo G451_FORWARD_PRESENT_REVIEW
             else echo G451_FORWARD_SUBMITTED; fi ;;
esac >COMPLETE
sha256sum job.sbatch revision.txt >artifacts.sha256
if [[ $name == "$CORRUPT" ]]; then echo edit >>revision.txt; fi
""")
            args = [REV, stage,"13", REV,"21","22"]
            if stage!="z29":
                args += ["11","12","00006"]
            env = dict(os.environ, ROOT=d, STAGE=stage, FAIL=fail, CORRUPT=corrupt,
                       SLURM_NTASKS="1", SLURM_JOB_ID="47", SLURM_CPUS_PER_TASK="2")
            proc = subprocess.run(["/bin/bash",job,*args],env=env,capture_output=True,text=True,timeout=20)
            visited = (root/"visited").read_text().splitlines()
            target = root/"analysis/g451_epoch_chain_47"
            self.assertEqual((target/"COMPLETE").exists(), proc.returncode==0)
            if proc.returncode==0:
                subprocess.run(["sha256sum","--strict","--status","-c","artifacts.sha256"],
                               cwd=target,check=True)
            return proc.returncode,visited

    def test_phases(self):
        for stage in ("z29","z24","z19","z14","z9","z7","z4","z3","z2","z1","z0"):
            code, visited = self.run_shell(stage)
            self.assertEqual(code,0)
            self.assertEqual(visited[1], f"rar_epoch {REV} 47 {REV}")
            self.assertEqual(visited[2], f"resolution {REV} {stage} 47 22 {REV} 47")
            self.assertEqual(len(visited),4)
            suffix = "" if stage in ("z29","z24") else " 47 47"
            self.assertEqual(visited[3], f"forward {REV} {stage[1:]} 21 22 47 {REV}"+suffix)

    def test_present_age(self):
        from zoom_paired_ages import elapsed_myr
        args = (67.36, .0493017, .9506983, 0.)
        self.assertAlmostEqual(elapsed_myr(1+2.e-15,*args),elapsed_myr(1.,*args),places=8)
        with self.assertRaises(AssertionError):
            elapsed_myr(1.001,*args)

    def test_late_bash_arguments(self):
        """Parse the actual Slurm scripts up to their first input or output access."""
        with TemporaryDirectory() as d:
            root = Path(d)
            def prefix(role, end, fields):
                p = root/role
                code, sep, _ = (HERE/("g451_"+role+".sbatch")).read_text().partition(end)
                self.assertTrue(sep)
                code = code.replace("base=/gpfs/kjhan/RAR_QUMOND","base="+d)
                code = code.replace("module purge","true")
                p.write_text(code+'\necho '+fields+'\n')
                return p
            resume = prefix("resume","remap=false","$previous $phase $readout $writeout $fixed_epoch")
            pair = prefix("pair_update","show(){","$pair_previous $stage $pair_number $pqnum $num")
            for z in (4,3,2,1):
                index = 16-z
                for branch,add in (("l",0),("q",0),("q",1)):
                    prev = format(index+add,"05d")
                    dst = format(index+add+1,"05d")
                    if add:
                        out = root/f"runs/g451_z{z}_q_12/output_{prev}"
                        out.mkdir(parents=True)
                        (out/f"data_{prev}.h5").touch()
                    raw = subprocess.check_output(["/bin/bash",resume,REV,"g451",f"--same-z{z}",
                                                   "12",branch,"13","b"*64],text=True).split()
                    self.assertEqual(raw[:-1],[f"z{z}",f"z{z-1}",prev,dst])
                    self.assertEqual(float(raw[-1]),1/z)
                    vals = subprocess.check_output(["/bin/bash",pair,REV,f"z{z-1}","10",REV,
                                                    "11","12","13","14",prev],text=True).split()
                    self.assertEqual(vals,[f"z{z}",f"z{z-1}",f"{index:05d}",prev,f"{index+1:05d}"])

    def test_empty_sphere(self):
        import g451_radial_flow as flow
        from types import SimpleNamespace
        import numpy as np
        from unittest.mock import MagicMock
        pos = [0.3,0.6,0.4]
        state = dict(aexp=1., box_kpc=37110., peaks=dict(full=dict(xyz_box=pos)))
        model = dict(z0=dict(models=dict(l=state,q=state)))
        g = dict(xyz_box=pos,bulk_kms=None,local_gas_cells=0,status="unresolved_spin")
        frame = dict(profiles=dict(a=g),selections=dict(full="a",partner_full="a"))
        h = MagicMock()
        h.__enter__.return_value.__getitem__.return_value.attrs = {
            k:np.array(v) for k,v in dict(aexp=1.,h0=67.,omega_m=.3,boxlen_ini=25.).items()}
        meta = dict(aexp=1.,H0=67.,omega_m=.3,omega_l=.7,omega_k=0.)
        units = SimpleNamespace(box_kpc=37110.,time_seconds=1.e16)
        with patch.object(flow.h5py,"File",return_value=h), patch.object(flow,"read_info",return_value=meta), \
             patch.object(flow,"physical_units",return_value=units), patch.object(flow,"leaf_forces",side_effect=AssertionError):
            result = flow.measure(Path("data_00016.h5"),"z0","q",dict(z0=dict(q=frame)),model)
        self.assertEqual(set(result["unavailable"]),set("lq"))
        self.assertEqual((result["l"],result["q"]),({},{}))

    def test_terminal_review(self):
        from contextlib import chdir
        incomplete = dict(decision="continue_hydro", lcdm_resolution=None)
        no_interval = dict(incomplete, candidate_intervals_proper_kpc=[],
                           candidate_intervals_by_model_proper_kpc=dict(l=[],q=[]))
        need_resolution = dict(no_interval, candidate_intervals_proper_kpc=[[1,2]])
        cases = ((incomplete,"missing_rar_measurement"),
                 (no_interval,"no_shared_rotation_interval"),
                 (need_resolution,"missing_resolution_measurement"),
                 (dict(need_resolution, lcdm_resolution=dict(meets_target=False)),
                  "insufficient_cdm_resolution"),
                 (dict(need_resolution, lcdm_resolution=dict(meets_target=True),
                       single_star_dependent_models=["q"]), "stellar_axis_depends_on_one_star"),
                 (dict(decision="compare_stellar_frame_curves"),None))
        for row,reason in cases:
            with self.subTest(reason=reason), TemporaryDirectory() as d, chdir(d), \
                 patch.object(forward,"ANALYSIS",Path(d)), patch.dict(os.environ,SLURM_JOB_ID="47"), \
                 patch.object(forward,"pair_paths",return_value={}), redirect_stdout(io.StringIO()), \
                 patch.object(forward,"review_rotation",return_value=dict(row)), \
                 patch.object(forward.scheduler,"accounting",side_effect=AssertionError), \
                 patch.object(forward,"dispatch",side_effect=AssertionError):
                root = Path(d)/"g451_epoch_chain_47"
                root.mkdir()
                (root/"binding.txt").write_text(f"{REV} z0 47 21 22\n")
                (root/"job.sbatch").write_bytes((HERE/"g451_epoch_chain.sbatch").read_bytes())
                forward.main(REV,"0","21","22","47",REV,"47","47")
                answer = json.loads(Path("rotation_review.json").read_text())
                self.assertEqual(answer["decision"],"stop_at_present" if reason else row["decision"])
                self.assertEqual(answer.get("reason"),reason)
                self.assertFalse(Path("jobs.json").exists())

    def test_late_gas_apertures(self):
        import g451_centre_rings as rings
        import numpy as np
        from zoom_tag_spin import GasMoment
        position = (0.1,0.2,0.3)
        peaks = {key:dict(xyz_box=position) for key in ("tag","full","intersection")}
        models = {key:dict(peaks=peaks) for key in "lq"}
        m = GasMoment()
        with patch.object(rings,"aperture_moments",return_value={position:m}):
            with self.assertRaises(rings.UnresolvedSpin):
                rings.centred_profiles(None,"l",models)
            def sample():
                result = rings.centred_profiles(None,"l",models,allow_unresolved=True)
                return result["profiles"][result["selections"]["tag"]]
            self.assertIsNone(sample()["bulk_kms"])
            self.assertEqual(sample()["rings"],[])
            m.add(np.ones(3),np.zeros((3,3)),np.ones((3,3)))
            self.assertEqual(sample()["bulk_kms"],[1.,1.,1.])
            self.assertEqual(sample()["status"],"unresolved_spin")
            m.angular[0] = np.nan
            with self.assertRaisesRegex(ValueError,"Nonfinite"):
                sample()

    def test_stop_on_bad_pair(self):
        for case in (dict(fail="pair_update"),dict(corrupt="pair_update")):
            code, visited = self.run_shell("z29",**case)
            self.assertNotEqual(code,0)
            self.assertEqual(len(visited),1)

    def test_optional_and_required_phases(self):
        for name in ("rar_epoch","resolution"):
            code, visited = self.run_shell("z14",fail=name)
            self.assertEqual(code,0)
            self.assertTrue(visited[-1].startswith("forward "))
        self.assertNotEqual(self.run_shell("z14",fail="forward")[0],0)


if __name__ == "__main__":
    unittest.main()
