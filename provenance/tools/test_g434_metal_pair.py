import copy
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from lcdm_g434_metal_pair import initial_gas_bounds, gas_mass_audit
from lcdm_g434_metal_pair import cooling_mesh, base_energy_check, composition, clocks, inventory, report, initial_particles

BASE = Path(__file__).resolve().parents[1]/"results/lcdm_g434_enclosing_z99_1746560/reader_1746923"


ORDER = [12,12,11,12,12,11,10,12,12,11,12,12,11,10,9,8]
LIVE = {8:16727318,9:183551,10:466161,11:1629105,12:67536952}


def log(metal, change=None, *, increment=None, live=50, archived=False):
    gas = [1.,0.,0.,0.,10.,1.e-50 if metal else .1]+[0.]*11+[.1 if metal else 0.]
    particles = [live,75559226 if archived else 50,1.-.04930169880390167/.3149999976158142]+[0.]*9
    if change:
        particles[change[0]] = change[1]
    def record(label):
        return ("RAR_GLOBAL_INVENTORY_V1"+label+" 0 .01 18\n"+
                " ".join(map(str,gas+particles))+"\n")
    before = record("before_cooling")
    gas[4] += (-2.-.5*int(metal)) if increment is None else increment
    ranks = "".join(f" npart= {8 if r==1 else 6} / 10 for PE= {r}\n" for r in range(1,9))
    if archived:
        with gzip.open(BASE/"run.log.gz","rt") as stream:
            ranks = "".join(line for line in stream if "npart=" in line)
    return ranks+before+record("after_cooling")


def synthetic_initial_files(d):
    # A complete tree with 50 leaves cannot cover L8, so use archived counts
    # in the integration fixtures and retain the synthetic energy increments.
    for name in ("reader_density_check.json","density_velocity.json"):
        (d/name).write_bytes((BASE/name).read_bytes())
    (d/"geometry_z99.json").write_bytes((BASE.parent/"measured/geometry_z99.json").read_bytes())


class PairTest(unittest.TestCase):
    def test_initial_gas_mass_enclosure(self):
        raw = json.loads((BASE.parent/"measured/geometry_z99.json").read_text())
        modes = json.loads((BASE/"density_velocity.json").read_text())
        reader = json.loads((BASE/"reader_density_check.json").read_text())
        bounds = initial_gas_bounds(raw,modes,reader)
        self.assertEqual(bounds["replaced_volume_fraction"],40644/8**8)
        low,high = bounds["relative_to_cosmic_minus_one"]
        self.assertTrue(-.004<low<0<high<.004)
        fb = bounds["cosmic_baryon_fraction"]
        state = dict(gas_mass_code=fb,dm_mass_code=1-fb)
        self.assertTrue(gas_mass_audit(bounds,state)["within_initial_interval"])
        state["gas_mass_code"] = bounds["gas_mass_code"][1]+.01
        self.assertAlmostEqual(gas_mass_audit(bounds,state)["minimum_absolute_change_code"],.01)
        reader["levels"][-1]["leaves"] -= 1
        with self.assertRaisesRegex(ValueError,"cover"):
            initial_gas_bounds(raw,modes,reader)

    def test_uniform_mass(self):
        raw = json.loads((BASE.parent/"measured/geometry_z99.json").read_text())
        modes = json.loads((BASE/"density_velocity.json").read_text())
        reader = json.loads((BASE/"reader_density_check.json").read_text())
        modes["gas_zero_mode"]["mean_delta"] = 0.
        for row in reader["levels"]:
            row["full_min_delta"] = 0.
            raw["levels"][str(row["level"])]["fields"]["ic_deltab"].update(min=0.,max=0.)
        result = initial_gas_bounds(raw,modes,reader)
        self.assertEqual(result["relative_to_cosmic_minus_one"],[0.,0.])

    def test_archived_initial_dm_counts(self):
        with gzip.open(BASE/"run.log.gz","rt") as stream:
            counts = "".join(line for line in stream if "npart=" in line)
        levels = json.loads((BASE/"reader_density_check.json").read_text())["levels"]
        leaves = sum(r["leaves"] for r in levels)
        self.assertEqual(sum(initial_particles(counts,leaves).values()),75559226)
        for bad in (counts+counts,counts.replace("9329701","9329700"),
                    counts.replace("32000000","100")):
            with self.assertRaises(ValueError):
                initial_particles(bad,leaves)

    def test_reject_wrong_mass_sinks_and_link_faults(self):
        for change in [(1,49),(2,1.)]+[(i,1) for i in range(3,12)]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                inventory(log(True,change),True,50)
        with self.assertRaisesRegex(ValueError,"changed the particle"):
            inventory(log(True).replace(" 50 50 "," 50 49 ",1),True,50)

    def test_primordial_inventory(self):
        raw = log(True)
        data = raw.replace("1e-50 0.0 0.0 0.0", "1e-50 0.76 0.24 0.0")
        result = inventory(data, True, 50, primordial=True)
        self.assertEqual(result["element_fractions_slots_7_to_17"], [.76,.24]+[0.]*9)
        self.assertTrue(result["primordial_checked"])
        for bad in (raw, data.replace("0.76 0.24","0.24 0.76"),
                    data.replace("0.24 0.0","0.24 0.1"),data.replace("0.76","0.75",1)):
            with self.assertRaises(ValueError):
                inventory(bad, True, 50, primordial=True)

    def test_lowz_mass_budget(self):
        z = 2.**-26
        def make(**changes):
            fractions = [z,.75,.25-z,0.,0.,z]+[0.]*6
            for slot,value in changes.items():
                fractions[int(slot)-6] = value
            return log(True).replace("1e-50 "+"0.0 "*11,
                                     " ".join(map(str,fractions))+" ")
        state = inventory(make(),True,50,lowz=True)
        self.assertEqual(state["lowz_check"]["oxygen_mass_code"],z)
        self.assertEqual(state["lowz_check"]["heavy_minus_z"],0.)
        self.assertEqual(state["lowz_check"]["h_he_z_minus_one"],0.)
        for slot,value in [(6,1.e-50),(7,.76),(8,.25),(11,0.),(11,z*1.000000001),(17,1.e-22)]:
            with self.subTest(slot=slot),self.assertRaisesRegex(ValueError,"Low-Z"):
                inventory(make(**{str(slot):value}),True,50,lowz=True)
        with self.assertRaises(ValueError):
            inventory(make(),True,50,primordial=True,lowz=True)
        with self.assertRaises(ValueError):
            inventory(make(),True,50)

    def test_mask_in_metal_slot(self):
        with self.assertRaises(ValueError):
            inventory(log(False),True,50)
        with self.assertRaises(ValueError):
            inventory(log(True).replace("1e-50","0.25"),True,50)
        with self.assertRaises(ValueError):
            inventory(log(True).replace("1e-50","0",1),True,50)
        self.assertEqual(inventory(log(False),False,50)["mask_mass_code"],.1)

    def test_base_energy_isolation(self):
        raw = log(False)
        state = inventory(raw,False,50)
        fine = dict(level=12,committed_energy_code=100.)
        base = dict(level=8,leaf_updates=10,nonfinite_cells=0,step=0,aexp=.01,
                    energy_unit_erg=3.,committed_energy_code=-2.)
        check = base_energy_check(state,[fine,base],10)
        self.assertEqual(check["global_change_erg"],-6.)
        self.assertEqual(check["residual_erg"],0.)
        self.assertTrue(check["accepted_exceeds_allowance"])
        for bad in ([fine],[base,base],[base,fine],[dict(base,leaf_updates=11)],
                    [dict(base,committed_energy_code=-1.)],[dict(base,aexp=.02)]):
            with self.assertRaises(ValueError):
                base_energy_check(state,bad,10)
        zero = dict(state,total_energy_after_code=10.,base_cooling_total_energy_change_code=0.)
        tiny = base_energy_check(zero,[dict(base,committed_energy_code=1.e-16)],10)
        self.assertFalse(tiny["accepted_exceeds_allowance"])
        with self.assertRaisesRegex(ValueError,"momentum"):
            inventory(raw.replace("0.0 8.0","1.0 8.0"),False,50)

    def test_adaptive_leaf_inventory(self):
        import re
        with gzip.open(BASE/"run.log.gz","rt") as stream:
            grids = {int(i):int(n) for i,n in re.findall(r"Level +([89]|1[012]) has +(\d+) grids", stream.read())}
        self.assertEqual({i:8*n-grids.get(i+1,0) for i,n in grids.items()},LIVE)
        calls = [dict(level=i,leaf_updates=LIVE[i]) for i in ORDER]
        calls[0]["leaf_updates"] -= 8  # Earlier subcycles need not share the last mesh.
        self.assertEqual(cooling_mesh(calls),LIVE)
        for bad in (calls[1:],calls+[calls[-1]],calls[:-1]+[dict(calls[-1],leaf_updates=LIVE[8]+1)],
                    calls[:-5]+[dict(calls[-5],leaf_updates=LIVE[12]-8)]+calls[-4:]):
            with self.assertRaises(ValueError):
                cooling_mesh(bad)
        with self.assertRaises(ValueError):
            inventory(log(False),False,50,live_leaves=sum(LIVE.values()))
        with self.assertRaises(ValueError):
            inventory(log(False,(1,51),live=sum(LIVE.values())),False,50,live_leaves=sum(LIVE.values()))

    def test_composition(self):
        with tempfile.TemporaryDirectory() as tmp:
            a,b,c = [Path(tmp)/name for name in ("control","metal","primordial")]
            for i,d in enumerate((a,b,c)):
                d.mkdir()
                for name in ("solver_revision.txt","baseline.nml","ic_source.txt",
                             "selected_inputs.sha256","solver_build_payload.sha256"):
                    (d/name).write_text("same")
                (d/"COMPLETE").write_text("RAMSES_dumps=0\n")
                (d/"effective.nml").write_text("  metal=.true.\n" if i else "  metal=.false.\n")
                raw = "Fine step=0 t=0 dt=1 a=.01\nFine step=1 t=1 dt=1 a=.01\n"+log(i,live=sum(LIVE.values()),increment=[-2.,-4.,-3.][i],archived=True)
                if i==2:
                    raw = raw.replace("1e-50 0.0 0.0 0.0","1e-50 0.76 0.24 0.0")
                (d/"run.log").write_text(raw)
                synthetic_initial_files(d)
                calls = [dict(level=l,step=0,aexp=.01,time_code=t,leaf_updates=LIVE[l],energy_unit_erg=2.+t,
                              nonfinite_cells=0,heating_rhs_code=1.,cooling_rhs_code=[1e20,3.,4.][i],
                              committed_energy_code=[-2.,-4.,-3.][i]) for t,l in enumerate(ORDER)]
                data = dict(thermal=dict(initial_T_over_mu_K=100.,coarse_table_updates=1,budget=dict(calls=calls)))
                (d/"density_floor_summary.json").write_text(json.dumps(data))
            r = composition(a,b,c)
            self.assertEqual(r["base_energy"]["primordial"]["accepted_erg"],-51.)
            self.assertEqual(r["explicit_h_he"]["levels"][12]["net_source_delta_erg"],-60.)
            for key,value in (("metal_switch",-304.),("explicit_h_he",152.),("combined",-152.)):
                self.assertEqual(r[key]["all_levels"]["committed_energy_delta_erg"],value)
            for name,other in (("effective.nml","different"),("solver_build_payload.sha256","other"),
                               ("COMPLETE",""),("run.log",raw)):
                saved = (b/name).read_text()
                (b/name).write_text(other)
                with self.subTest(name=name), self.assertRaises(ValueError):
                    composition(a,b,c)
                (b/name).write_text(saved)

    def test_paired_reports(self):
        with gzip.open(BASE/"run.log.gz","rt") as f:
            clock_log = "".join(line for line in f if "Fine step=" in line)
        self.assertEqual(len(clocks(clock_log)),9)
        with tempfile.TemporaryDirectory() as tmp:
            a,b = Path(tmp)/"control",Path(tmp)/"metal"
            for i,d in enumerate((a,b)):
                d.mkdir()
                for name in ("solver_revision.txt","baseline.nml","ic_source.txt","selected_inputs.sha256"):
                    (d/name).write_text("same")
                (d/"run.log").write_text(clock_log+log(i,live=sum(LIVE.values()),archived=True))
                synthetic_initial_files(d)
                calls = [dict(level=l,step=0,aexp=.01,time_code=t,leaf_updates=LIVE[l],energy_unit_erg=2.+t,
                              nonfinite_cells=0,heating_rhs_code=1.,cooling_rhs_code=3.+i,
                              committed_energy_code=-2.-.5*i) for t,l in enumerate(ORDER)]
                data = dict(thermal=dict(initial_T_over_mu_K=100.,coarse_table_updates=1,budget=dict(calls=calls)))
                (d/"density_floor_summary.json").write_text(json.dumps(data))
            control = report(a)
            self.assertIsNone(control["inventory"]["metal_fraction"])
            self.assertEqual(control["inventory"]["dm_count"],75559226)
            self.assertFalse(control["gas_mass_audit"]["within_initial_interval"])
            self.assertEqual(control["inventory"]["leaf_count"],86543087)
            self.assertEqual(control["cooling_leaves_by_level"],LIVE)
            result = report(b,a)
            self.assertEqual(result["inventory"]["metal_fraction"],1e-50)
            self.assertEqual(result["thermal"]["levels"][12]["net_source_delta_erg"],-60.)
            self.assertEqual(result["thermal"]["all_levels"]["committed_energy_delta_erg"],-76.)
            old = (b/"run.log").read_text()
            z = 2.**-26
            (b/"run.log").write_text(old.replace("1e-50 "+"0.0 "*11,
                f"{z} 0.75 {0.25-z} 0.0 0.0 {z} "+"0.0 "*6))
            low = report(b,a,lowz=True)
            self.assertEqual(low["inventory"]["lowz_check"]["metal_mass_code"],z)
            self.assertIn("oxygen-only",low["thermal"]["sign"])
            (b/"run.log").write_text(clock_log+log(True,live=sum(LIVE.values()),archived=True).replace(" 0.1 ", " 0.2 "))
            with self.assertRaisesRegex(ValueError,"mask_mass_code"):
                report(b,a)
            (b/"run.log").write_text(clock_log+log(True,live=sum(LIVE.values()),archived=True))
            for key in ("time_code","aexp","leaf_updates","energy_unit_erg","nonfinite_cells"):
                bad = copy.deepcopy(data)
                bad["thermal"]["budget"]["calls"][1][key] += 1
                (b/"density_floor_summary.json").write_text(json.dumps(bad))
                with self.assertRaisesRegex(ValueError,"cooling call"):
                    report(b,a)
            (b/"selected_inputs.sha256").write_text("other")
            with self.assertRaisesRegex(ValueError,"Mismatched inputs"):
                report(b,a)
