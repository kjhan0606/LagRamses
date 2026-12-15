import tempfile
from pathlib import Path
import unittest

from lcdm_g434_jeans_step import compare, prepare


def log(loss):
    rows=["Run completed","IC/namelist omega_b consistent","IC refinement map fixed",
          "FFTW3 CPU direct Poisson solver enabled","FFT direct solve DONE","eEOS polytropic floor:"]
    for step in (0,1):
        rows.append(f"Main step= {step+1} mcons=0 econs=.01 epot=-1 ekin=.1 eint=.1")
        for level in (3,4,5):
            rows.append(f"RAR_JEANS_V1 1 {step} {level} 3 0 .02 {loss} 0 .2 0 0")
            rows.append(f"[RAR_FRW_CLOCK] level={level} end=2 dt=1 seconds=10 endpoint_seconds=11")
            rows.append(f"[RAR_COOLING_LEVEL] level={level} step={step} aexp=.021 time_code=2 "
                        "leaf_updates=3 nonfinite_cells=0 committed_energy_code=-.01")
    return "\n".join(rows)


class Step(unittest.TestCase):
    def test_first_only(self):
        output=compare(dict(legacy=log(2),proper=log(1)))
        self.assertEqual(output["first_proper_minus_legacy"]["floor_abs_momentum_loss"],-3.)

    def test_thermal(self):
        cases = ("proper","thermal")
        thermal = log(0).replace(" 0 .2 0 0"," .2 0 0 0")
        output = compare(dict(proper=log(1),thermal=thermal),cases)
        self.assertEqual(output["first_thermal_minus_proper"]["floor_abs_momentum_loss"],-3.)
        self.assertAlmostEqual(output["first_totals"]["thermal"]["energy_added"],.6)
        self.assertEqual(output["first_totals"]["proper"]["floor_cells"],9)
        for bad in (log(0),thermal.replace(" .02 0 "," .02 1 ",1),
                    thermal.replace(" 3 0 .02"," 3 1 .02",1)):
            with self.assertRaises(ValueError):
                compare(dict(proper=log(1),thermal=bad),cases)

    def test_failures(self):
        for source,target in (("RAR_JEANS_V1","missing"),("Run completed","Too many iterations in solve_cooling Run completed"),(" .02 "," .03 "),("nonfinite_cells=0","nonfinite_cells=1"),
                              ("end=2","end=4"),("mcons=0","mcons=nan"),(" 3 0 .02"," 0 0 .02"),("Run completed","failed to converge")):
            with self.subTest(source=source),self.assertRaises(ValueError):
                compare(dict(legacy=log(2),proper=log(1).replace(source,target,1)))

    def test_fixture(self):
        raw=Path("/gpfs/kjhan/RAR_QUMOND/runs/qumond_cosmo_step_1607453")
        if not raw.exists():
            self.skipTest("Requires the archived GRAFIC inputs")
        archive=Path(__file__).resolve().parents[1]/"results/qumond_cosmo_cooling_1607453"
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            prepare(root,archive,raw)
            self.assertEqual(len(list(root.glob("ic*/ic_*"))),18)
            body=(root/"legacy/effective.nml").read_text()
            self.assertEqual(body,(root/"proper/effective.nml").read_text())
            self.assertIn(" courant_factor=0.004\n",body)
            self.assertEqual(body.replace(" courant_factor=0.004\n"," courant_factor=0.4\n").replace(" jeans_ncells=4."," jeans_ncells=0."),
                             (archive/"newtonian/effective.nml").read_text())
