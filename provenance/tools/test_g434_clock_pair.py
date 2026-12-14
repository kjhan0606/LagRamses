import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from lcdm_g434_clock_pair import COMMON, compare, response
from test_g434_metal_pair import ORDER, LIVE


def thermal(scale):
    calls = [dict(level=i, step=0, leaf_updates=LIVE[i], nonfinite_cells=0, energy_unit_erg=2.,
                  time_code=j, aexp=.01, heating_rhs_code=4.*scale, cooling_rhs_code=6.*scale,
                  committed_energy_code=-2.*scale) for j,i in enumerate(ORDER)]
    return dict(budget=dict(calls=calls), initial_T_over_mu_K=100., coarse_table_updates=1)


class ClockPair(unittest.TestCase):
    def setUp(self):
        self.clock = dict(mode="integrated", duration_ratios=[.75]*16)

    def test_fixed_power_and_cancellation(self):
        old, new = thermal(1.), thermal(.75)
        result = response(old,new,self.clock)
        totals = result["all_levels"]
        self.assertEqual(totals["committed_energy_duration_erg"],16.)
        self.assertEqual(totals["committed_energy_remainder_erg"],0.)
        self.assertEqual(totals["stored_minus_source_delta_erg"],0.)
        self.assertEqual(result["levels"][12]["committed_energy_delta_erg"],8.)
        for row in new["budget"]["calls"][:8]:
            row["committed_energy_code"] = -2.5
        totals = response(old,new,self.clock)["all_levels"]
        self.assertEqual(totals["sum_abs_call_change_erg"],16.)
        self.assertEqual(totals["signed_over_absolute_change"],0.)
        self.assertEqual(totals["stored_minus_source_delta_erg"],-16.)
        self.assertIsNone(response(old,old,self.clock)["all_levels"]["signed_over_absolute_change"])

    def test_incompatible(self):
        old = thermal(1.)
        for key in ("leaf_updates","aexp","time_code","energy_unit_erg","nonfinite_cells"):
            changed = copy.deepcopy(old)
            changed["budget"]["calls"][0][key] += 1
            with self.assertRaises(ValueError):
                response(old,changed,self.clock)
        for ratios in ([.75]*15, [1.]*16):
            with self.assertRaises(ValueError):
                response(old,old,dict(duration_ratios=ratios))

    def test_manifests(self):
        def checksum(d, names, dest):
            lines = [hashlib.sha256((d/name).read_bytes()).hexdigest()+"  "+name for name in names]
            (d/dest).write_text("\n".join(lines)+"\n")
        with tempfile.TemporaryDirectory() as tmp:
            roots = [Path(tmp)/mode for mode in ("endpoint","integrated")]
            for i,d in enumerate(roots):
                d.mkdir()
                for name in COMMON:
                    (d/name).write_text(name)
                (d/"clock_mode.txt").write_text(d.name)
                (d/"baseline.nml").write_text("  cooling=.false.\n  haardt_madau=.false.\n")
                (d/"effective.nml").write_text("  cooling=.true.\n  haardt_madau=.true.\n  cooling_method='original'\n"
                                               "  cooling_varmax=4.0d0\n  J21=0.0d0\n  z_reion=8.5d0\n")
                (d/"COMPLETE").write_text("RAMSES_dumps=0\n")
                checksum(d,COMMON+("clock_mode.txt",),"inputs.sha256")
                ticks = [[j,j,1,j] for j in range(9)]
                ticks[-1][2] += i
                state = dict(fine_steps=ticks, gas_mass_audit=dict(within_initial_interval=True),
                             initial_dm_by_rank={}, initial_leaves=1, cooling_leaves_by_level=LIVE, base_energy={})
                report = dict(metal_enabled=False, matched_initial_density=True,
                              clock_audit=dict(native_clock=self.clock if i else dict(mode="endpoint")))
                files = {"thermal_pair.json":report, "scalar_inventory.json":state,
                         "density_floor_summary.json":dict(thermal=thermal(1.-i*.25)),
                         "reader_density_check.json":{}, "run.log":""}
                for name, data in files.items():
                    (d/name).write_text(json.dumps(data))
                checksum(d,["inputs.sha256",*files],"artifacts.sha256")
            self.assertEqual(compare(*roots)["thermal"]["all_levels"]["committed_energy_delta_erg"],16.)
            with self.assertRaisesRegex(ValueError,"configuration"):
                compare(*roots[::-1])
            ticks[3][2] += 1
            (d/"scalar_inventory.json").write_text(json.dumps(state))
            with self.assertRaisesRegex(ValueError,"Unverified"):
                compare(*roots)
            checksum(d,["inputs.sha256",*files],"artifacts.sha256")
            with self.assertRaisesRegex(ValueError,"fine intervals"):
                compare(*roots)


class CompositionClock(unittest.TestCase):
    def test_reader_arguments(self):
        import subprocess
        runner = Path(__file__).with_name("lcdm_g434_l12_density_reader.sbatch").read_text()
        # Run only the argument parser, with no Slurm, IC or build access.
        parser = runner[runner.index("clock_mode="):runner.index("check_group434_mass()")]
        command = ('set -eu\nbase=/synthetic\n'+parser+
                   'echo "$clock_mode" "$RAR_COOLING_FRW_INTEGRAL" "$clock_build" "$@"')
        def parse(mode,*extra):
            return subprocess.run(["bash","-c",command,"runner","--clock-"+mode,
                                   "a"*40,"1746560","100","b"*64,*extra],
                                  text=True,capture_output=True)
        for variant in ("metal","primordial"):
            mode = "integrated-"+variant
            self.assertNotEqual(parse(mode).returncode,0)
            self.assertNotEqual(parse(mode,"0").returncode,0)
            result = parse(mode,"201")
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(result.stdout.split(),["integrated","1","/synthetic/builds/g434_clock_100",
                             "--enclosing-z99-"+variant,"a"*40,"1746560","201"])
        self.assertNotEqual(parse("endpoint-metal","201").returncode,0)
        for mode,flag in [("endpoint","0"),("integrated","1")]:
            self.assertEqual(parse(mode).stdout.split()[:2],[mode,flag])
            self.assertNotEqual(parse(mode,"201").returncode,0)

    def test_no_mixed_clocks(self):
        from lcdm_g434_metal_pair import matched_clock
        with tempfile.TemporaryDirectory() as temp:
            a,b = (Path(temp)/name for name in ("metal","control"))
            a.mkdir()
            b.mkdir()
            self.assertEqual(matched_clock(a,b),"legacy")
            clock = dict(mode="integrated",checked_calls=16,integrated_Myr=2.86,duration_ratios=[.96]*16)
            def write(folder,mode,record):
                (folder/"clock_mode.txt").write_text(mode)
                (folder/"thermal_pair.json").write_text(json.dumps(dict(clock_audit=dict(native_clock=record))))
            write(a,"integrated",clock)
            with self.assertRaises(ValueError):
                matched_clock(a,b)
            write(b,"integrated",clock)
            self.assertEqual(matched_clock(a,b),"integrated")
            for bad in (dict(checked_calls=15),dict(integrated_Myr=2.87),dict(mode="endpoint"),
                        dict(duration_ratios=[.96]*15+[.95])):
                write(b,"integrated",dict(clock,**bad))
                with self.assertRaises(ValueError):
                    matched_clock(a,b)
