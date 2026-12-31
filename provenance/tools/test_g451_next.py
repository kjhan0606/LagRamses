"""Offline tests for the G451 decision. No call to sbatch and no hydro evolution."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import g451_next as app
import g451_window as window


class Release(unittest.TestCase):
    def setUp(self):
        self.start = Path.cwd()
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, self.start)
        root = Path(tmp.name)
        os.chdir(root)
        self.root=root
        self.base=root/"example"
        self.budget=self.base/"analysis/g451_budget_1907935"
        self.memory=self.base/"analysis/g451_resources_1907936"
        self.memory.mkdir(parents=True)
        forecast=dict(mode="z29",wall_limit_s=165600,models={},dump_pair_bytes=0)
        resources=app.read(self.start/"history.json")
        qbin = app.BASE/"builds/peak_delta_build_1804913/ramses_final3d"
        newbin = self.base/"builds/peak_delta_build_1804913/ramses_final3d"
        newbin.parent.mkdir(parents=True)
        newbin.symlink_to(qbin)
        for m,job in app.PARENTS.items():
            now = resources[m]["latest"]
            now.update(aexp=1/40,redshift=39.,step=1020 if m=="l" else 779)
            parent=self.base/"runs"/f"g451_z39_{m}_{job}"
            (parent/"output_00005").mkdir(parents=True)
            data=parent/"output_00005/data_00005.h5"
            data.write_bytes(b"example")
            now["checkpoint_bytes"]=data.stat().st_size
            forecast["dump_pair_bytes"]+=now["checkpoint_bytes"]
            prior="extend_l_1804770" if m=="l" else "step621_q_1804835"
            (parent/"ramses_final3d").symlink_to(app.BASE/"runs"/f"g451_{prior}/ramses_final3d")
            (parent/"zoom_hydro_runtime.sh").symlink_to(app.TOOLS/"zoom_hydro_runtime.sh")
            (parent/"summary.json").write_text(json.dumps(now))
            last=dict(start_step=772 if m=="l" else 621,noutput=1,scheduled_aout=1/40)
            (parent/"policy.json").write_text(json.dumps(last))
            deck=(app.DECKS/f"{m}_control.nml").read_text().replace("nstepmax=1202","nstepmax=1284")
            (parent/"effective.nml").write_text(deck)
            target=deck.replace("nrestart=4\n","nrestart=5\n").replace(
                f"nstepmax={last['start_step']+512}\n",f"nstepmax={now['step']+512}\n").replace(
                f"aout={1/40:.17g}\n",f"aout={1/30:.17g}\n")
            (self.budget/m).mkdir(parents=True)
            (self.budget/m/"effective.nml").write_text(target)
            mass=self.base/"analysis/zoom_mass_history_1907933/z39"/m
            mass.mkdir(parents=True)
            (mass/"summary.json").write_text(json.dumps(now))
            seg=dict(job=job,end_step=now["step"],bytes=now["checkpoint_bytes"])
            forecast["models"][m]=dict(segments=[seg],forecasts=dict(z29=resources[m]["forecasts"]["z39_to_z29"]))
        self.cost=self.budget/"budget.json"
        self.cost.write_text(json.dumps(forecast))
        (self.memory/"resources.json").write_text(json.dumps(resources))
        # Mock only the two unseen LCDM accounting rows by cloning the prior rank peaks.
        lines=(self.start/"rss.psv").read_text().splitlines()
        for job in ("1804836","1804895"):
            lines.extend([line.replace("1804770",job) for line in lines if line.startswith("1804770")])
        (self.memory/"rss.psv").write_text("\n".join(lines)+"\n")
        pair=self.base/"analysis/g451_pair_update_1907934"
        pair.mkdir(parents=True)
        paths=[self.base/"runs"/f"g451_z39_{m}_{j}/output_00005/data_00005.h5" for m,j in app.PARENTS.items()]
        (pair/"snapshots.txt").write_text(f"z39 {paths[0]} {paths[1]}\n")
        fixture=patch.object(app,"BASE",self.base)
        fixture.start()
        self.addCleanup(fixture.stop)

    def test_full_route(self):
        plan=app.inspect()
        self.assertEqual(plan["models"]["l"]["GiB_per_rank"],16)
        self.assertEqual(plan["models"]["q"]["GiB_per_rank"],20)
        calls=[]
        def record(args):
            calls.append(args)
            return str(100+len(calls))
        lock=self.root/"claim"
        ids=app.dispatch(plan,"f"*40,"99",lock,record)
        self.assertEqual(ids,dict(q="101",l="102",kin="103"))
        self.assertIn("--dependency=afterok:99",calls[0])
        self.assertIn("--dependency=afterok:99",calls[1])
        self.assertEqual(calls[0][-5:],["g451","--from-z39","1907888","q","--remap"])
        self.assertEqual(calls[1][-5:],["g451","--from-z39","1804895","l","1907888"])
        self.assertIn("--dependency=afterok:99:101:102",calls[2])
        self.assertEqual(calls[2][-5:],["z29","1907934",app.PAIR_REV,"102","101"])
        for cmd in calls:
            self.assertFalse(any(x.startswith(("--nodes","--exclusive","--nodelist")) for x in cmd))
        with self.assertRaises(FileExistsError):
            app.dispatch(plan,"f"*40,"99",lock,record)
        self.assertEqual(len(calls),3)
        print(json.dumps(calls),flush=True)

    def cost_multiplier(self,factor):
        path=self.memory/"resources.json"
        data=app.read(path)
        for key,row in data["q"]["forecasts"].items():
            row["previous_max_ratio"]*=factor
            row["stress_hours"]=row["longest_hours"]*row["previous_max_ratio"]
            row["below_limits"]=row["stress_hours"]<46
        path.write_text(json.dumps(data))
        budget=app.read(self.cost)
        budget["models"]["q"]["forecasts"]["z29"]=data["q"]["forecasts"]["z39_to_z29"]
        self.cost.write_text(json.dumps(budget))

    def test_split_route(self):
        self.cost_multiplier(1.1)
        plan=app.inspect(split=True)
        self.assertEqual(plan["planned_bytes_including_midpoint"],21)
        self.assertEqual(plan["models"]["mid"]["aout"],1/35)
        self.assertEqual(plan["models"]["q"]["output"],"00007")
        self.assertIn("nrestart=5",Path("mid/effective.nml").read_text())
        self.assertIn(f"aout={1/35:.17g}\n",Path("mid/effective.nml").read_text())
        calls=[]
        def record(args):
            calls.append(args)
            return str(100+len(calls))
        ids=app.dispatch(plan,"f"*40,"99",self.root/"split",record)
        self.assertEqual(ids,dict(mid="101",q="102",l="103",kin="104"))
        self.assertEqual(calls[0][-4:],["g451","--to-z34","1907888","q"])
        self.assertEqual(calls[1][-4:],["g451","--from-z34","101","q"])
        self.assertIn("--dependency=afterok:99:101",calls[1])
        self.assertEqual(calls[2][-5:],["g451","--from-z39","1804895","l","1907888"])
        self.assertIn("--dependency=afterok:99:102:103",calls[3])
        self.assertEqual(calls[3][-6:],["z29","1907934",app.PAIR_REV,"103","102","101"])
        self.assertTrue(all("--remap" not in cmd for cmd in calls))
        self.assertTrue(all("--time=46:00:00" in cmd for cmd in calls[:3]))
        manifest=[json.loads(s) for s in (self.root/"split/children.jsonl").read_text().splitlines()]
        self.assertTrue(manifest[0]["namelist"].endswith("g451_z34_q_101/effective.nml"))
        self.assertTrue(manifest[1]["namelist"].endswith("g451_z29_q_102/effective.nml"))
        print(json.dumps(calls),flush=True)

    def test_skip_when_direct_fits(self):
        with self.assertRaisesRegex(ValueError,"Split only"):
            app.inspect(split=True)

    def test_overrun_at_midpoint(self):
        self.cost_multiplier(2.5)
        with self.assertRaisesRegex(ValueError,"Split only"):
            app.inspect(split=True)

    def test_inconsistent_windows(self):
        self.cost_multiplier(1.1)
        r=self.memory/"resources.json"
        data=app.read(r)
        data["q"]["forecasts"]["z34_to_z29"]["windows"]["12"]["steps"]=513
        r.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError,"time decision"):
            app.inspect(split=True)

    def test_split_storage(self):
        self.cost_multiplier(1.1)
        # The same free space fits the direct pair but cannot fit the third dump.
        with patch.object(app.shutil,"disk_usage",return_value=type("Space",(),{"free":8*app.GIB+40})):
            with self.assertRaisesRegex(ValueError,"extra dump"):
                app.inspect(split=True)

    def test_failure_reason(self):
        diagnostic="traceback\nValueError: check the measured rates and consider the intermediate epoch\n"
        failed="1892584|FAILED|1:0"
        self.assertEqual(window.check_direct(failed,diagnostic),"split")
        self.assertEqual(window.check_direct("1892584|COMPLETED|0:0",""),"skip")
        for record,log in [(failed,"unrelated"),("1892584|CANCELLED|1:0",diagnostic),
                           (failed,diagnostic+"another failure"),("1892584|TIMEOUT|0:0",diagnostic)]:
            with self.assertRaises(ValueError):
                window.check_direct(record,log)

    def test_reforecast(self):
        state=app.read(self.start/"history.json")["q"]["latest"]
        state.update(aexp=1/35)
        window.check_gas(state)
        for key in ("particles","active_stars","cumulative_births","sinks"):
            with self.assertRaises(ValueError):
                window.check_gas(dict(state,**{key:1}))
        head=dict(omega_m=.0493017,omega_k=0,omega_l=.9506983)
        rate={n:dict(step_s=350.,advance=.01) for n in (4,12)}
        def segment(step,start,end):
            return (dict(start_step=step,end_step=step+100,start_a=start,a=end,
                         first_s=400.,after_endpoint_s=30.,elapsed_s=35080.),rate,head)
        past=[segment(0,1/50,1/40),segment(100,1/40,1/35)]
        self.assertTrue(window.reforecast(past)["below_limits"])
        past[-1][0]["elapsed_s"]=165599.
        with self.assertRaisesRegex(ValueError,"Updated z34"):
            window.reforecast(past)
        past[-1][0]["start_step"]+=1
        with self.assertRaisesRegex(ValueError,"Discontinuous"):
            window.reforecast(past)

    def test_failed_second_submit(self):
        lock=self.root/"claimed"
        actions=iter(["100","invalid"])
        with self.assertRaises(ValueError):
            app.dispatch(app.inspect(),"f"*40,"99",lock,lambda args:next(actions))
        self.assertEqual(len((lock/"children.jsonl").read_text().splitlines()),1)

    def test_duplicate(self):
        runs=self.base/"runs"
        app.no_duplicate("rar-g451-next rar-g451-b-z29",runs)
        for value in ("rar-g451-z29-q","g451_resume.sbatch rev g451 --from-z39 1907888 q"):
            with self.assertRaises(ValueError):
                app.no_duplicate(value,runs)
        (runs/"g451_z34_q_99").mkdir()
        with self.assertRaises(ValueError):
            app.no_duplicate("",runs)

    def test_bad_budget(self):
        data=app.read(self.cost)
        data["models"]["q"]["forecasts"]["z29"]["stress_hours"]=46
        self.cost.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError,"measured rates"):
            app.inspect()

    def test_stale_deck(self):
        path=self.budget/"l/effective.nml"
        path.write_text(path.read_text().replace("cooling=.true.","cooling=.false."))
        with self.assertRaisesRegex(ValueError,"decks disagree"):
            app.inspect()

    def test_new_source(self):
        r=self.memory/"resources.json"
        stats=app.read(r)
        state=stats["q"]["latest"]
        state["cumulative_births"]=1
        r.write_text(json.dumps(stats))
        for folder in ("runs/g451_z39_q_1907888","analysis/zoom_mass_history_1907933/z39/q"):
            (self.base/folder/"summary.json").write_text(json.dumps(state))
        with self.assertRaisesRegex(ValueError,"star or sink"):
            app.inspect()

    def test_low_space(self):
        p=dict(l=dict(dump_bytes=20),q=dict(dump_bytes=10))
        with self.assertRaisesRegex(ValueError,"space"):
            app.storage(p,8*app.GIB+60,30)

    def test_standard_memory(self):
        path=self.memory/"resources.json"
        rows=app.read(path)
        rows["l"]["maximum_GiB"]=7.1
        path.write_text(json.dumps(rows))
        self.assertEqual(app.inspect()["models"]["l"]["GiB_per_rank"],32)


if __name__=="__main__":
    unittest.main()
