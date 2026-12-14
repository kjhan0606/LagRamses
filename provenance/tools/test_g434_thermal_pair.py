import copy
import gzip
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

from lcdm_g434_thermal_pair import paired, settings, audit_clocks

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT/"results/lcdm_g434_enclosing_z99_1746560/reader_1746923"


class ThermalTest(unittest.TestCase):
    def test_actual_settings(self):
        script = (ROOT/"tools/lcdm_g434_l12_density_reader.sbatch").read_text()
        transform = script.split("    cooling=.true.\n    haardt_madau=.true.\n")[1].split("    for setting")[0]
        ref = (BASE/"effective.nml").read_text()
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)/"effective.nml"
            path.write_text(ref)
            subprocess.run(["bash","-ec",'root=$1\n'+transform,"test",root],check=True)
            current = path.read_text()
        settings(ref,current)
        enriched = current.replace("  metal=.false.", "  metal=.true.")
        settings(ref,enriched,metal=True)
        with self.assertRaises(ValueError):
            settings(ref,enriched)
        with self.assertRaises(ValueError):
            settings(ref,current,metal=True)
        with self.assertRaises(ValueError):
            settings(ref,current.replace("aout=1.1","aout=0.1"))

    def test_cooling_endpoints_and_units(self):
        from lcdm_g434_metal_pair import clocks
        from test_g434_metal_pair import ORDER, LIVE
        with gzip.open(BASE/"run.log.gz","rt") as stream:
            log = "".join(line for line in stream if "Fine step=" in line)
        summary = json.loads((BASE/"density_floor_summary.json").read_text())
        ticks = clocks(log)
        calls = []
        for level,end in zip(ORDER,[1,2,2,3,4,4,4,5,6,6,7,8,8,8,8,8]):
            t,a = float(ticks[end][1])+1e-6,float(ticks[end][3])+1e-7
            h = 67.36000061035156/100
            rho = .3149999976158142*1.88e-29*h**2/a**3
            length = a*25*3.08e24/h
            time = a*a/(h*1e7/3.08e24)
            calls.append(dict(level=level,step=0,leaf_updates=LIVE[level],time_code=t,
                              aexp=a,energy_unit_erg=rho*length**3*(length/time)**2))
        summary["thermal"] = dict(coarse_table_updates=1,budget=dict(calls=calls))
        self.assertEqual(audit_clocks(log,summary)["checked_calls"],16)
        for i,key,value in [(0,"step",1),(0,"time_code",float(ticks[0][1])),
                            (2,"aexp",calls[2]["aexp"]+1e-9),
                            (3,"energy_unit_erg",calls[0]["energy_unit_erg"])]:
            bad = copy.deepcopy(summary)
            bad["thermal"]["budget"]["calls"][i][key] = value
            with self.subTest(i=i,key=key), self.assertRaises(ValueError):
                audit_clocks(log,bad)

    def test_friedmann_against_cosmic_age(self):
        import math
        from lcdm_g434_thermal_pair import friedmann_reference
        om = .3149999976158142
        ol = 1 - om
        def age(a):
            return 2*math.asinh(math.sqrt(ol/om)*a**1.5)/(3*math.sqrt(ol))
        def integrand(a):
            return 1/math.sqrt(a**3*(om+ol*a**3))
        for end in (.0102, .01108, .014, .019):
            # Independent integration in a, followed by the analytic age difference.
            da = (end-.01)/2048
            dt = math.fsum(da*integrand(.01+(i+.5)*da) for i in range(2048))
            ref = friedmann_reference([dt,dt], 1.)
            for key, value in (("proper_time_Myr", age(end)-age(.01)), ("end_aexp", end)):
                self.assertLess(ref[key][0], value)
                self.assertGreater(ref[key][1], value)
        for interval in ([0,1], [3,2], [11,12]):
            with self.assertRaises(ValueError):
                friedmann_reference(interval, 1.)

    def test_printed_durations(self):
        from lcdm_g434_thermal_pair import duration_bounds
        from lcdm_g434_metal_pair import clocks
        with gzip.open(BASE/"run.log.gz","rt") as stream:
            ticks = clocks("".join(line for line in stream if "Fine step=" in line))
        result = duration_bounds(ticks)
        ref = result["friedmann"]
        self.assertTrue(ref["end_overlaps_printed_aexp"])
        lo, hi = ref["proper_time_Myr"]
        self.assertTrue(2.8627 < lo < hi < 2.8632)
        for level in (8, 9, 10, 11, 12):
            trial = ref["trial_trapezoid_over_proper_minus_one"][level]
            self.assertLess(max(map(abs,trial)), ref["endpoint_over_proper_minus_one"][level][0])
        bounds = result["endpoint_duration_Myr"]
        self.assertEqual(bounds[8], bounds[9])
        for level in (9, 10, 11):
            self.assertGreater(bounds[level][0], bounds[level+1][1])
        lo, hi = result["base_over_finest_minus_one"]
        self.assertTrue(.090 < lo < hi < .096)
        # The last printed dt belongs to the next coarse step.
        changed = [list(row) for row in ticks]
        changed[-1][2] = "1.000E+00"
        self.assertEqual(duration_bounds(changed), result)
        changed[1][2] = "1.000E+00"
        with self.assertRaises(ValueError):
            duration_bounds(changed)
        # Small errors can accumulate even when adjacent clock pairs overlap.
        drift = [(i, -30+i*.20008, .2, .01+i*.0001) for i in range(9)]
        with self.assertRaisesRegex(ValueError, "durations disagree"):
            duration_bounds(drift)

    def test_native_integrals(self):
        from lcdm_g434_thermal_pair import check_integrals
        from test_g434_metal_pair import ORDER, LIVE
        hubble = 3.08e24/(67.36000061035156*1e5)
        def a(i):
            return .01+.0001*i
        log = "".join(f" Fine step= {j} t= {-32+.2*j:.5E} dt= 2.000E-01 a= {a(j):.3E}\n"
                      for j in range(9))
        calls, rows = [], []
        j = 0
        for level in ORDER:
            j += int(level == 12)
            stride = 2**min(12-level,3)
            end = -32+.2*j
            dt = .2*stride
            old = dt*hubble*a(j)**2
            new = sum(.2*hubble*a(i-.5)**2 for i in range(j-stride+1,j+1))
            calls.append(dict(level=level,time_code=end,aexp=a(j),leaf_updates=LIVE[level]))
            rows.append(f"[RAR_FRW_CLOCK] level={level} end={end} dt={dt} seconds={new} endpoint_seconds={old}\n")
        complete = log+"".join(rows)
        self.assertEqual(check_integrals(complete,calls,"integrated")["checked_calls"],16)
        self.assertEqual(check_integrals(log,calls,"endpoint")["mode"],"endpoint")
        for bad,mode in [(complete,"endpoint"),(log,"integrated"),(log+"".join(rows[:-1]),"integrated"),
                         (complete.replace(f" seconds={new} ",f" seconds={new*.9} "),"integrated"),
                         (complete.replace(" dt=0.2 "," dt=0.3 "),"integrated")]:
            with self.assertRaises(ValueError):
                check_integrals(bad,calls,mode)

    def test_calls(self):
        ref = json.loads((BASE/"reader_density_check.json").read_text())
        calls = [dict(level=i,leaf_updates=50,heating_rhs_code=4.,cooling_rhs_code=5.,
                      committed_energy_code=-.75,energy_unit_erg=2.) for i in range(8,13)]
        calls.append(dict(calls[-1],energy_unit_erg=4.))
        summary = dict(status="detailed",thermal=dict(initial_T_over_mu_K=90.,
                       budget=dict(calls=calls,nonfinite_updates=0)))
        result = paired(ref,ref,summary)["levels"][-1]
        self.assertEqual(result["net_source_erg"],-6.)
        self.assertEqual(result["stored_minus_source_erg"],1.5)
        changed = copy.deepcopy(ref)
        changed["levels"][0]["leaves"] += 1
        with self.assertRaises(ValueError):
            paired(ref,changed,summary)
        calls.pop(0)
        with self.assertRaises(ValueError):
            paired(ref,ref,summary)
