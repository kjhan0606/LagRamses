"""Use the MPI test record and synthetic step headers, never production data."""
from pathlib import Path
import tempfile
import unittest
from peak_r24_diagnosis import analyse, gate, outcome

fixture = Path(__file__).resolve().parents[1]/"results/peak_face_guard_1918940/reject.log"
lines = fixture.read_text().splitlines()


class Rejection(unittest.TestCase):
    def test_floor(self):
        for side in analyse(lines)["sides"].values():
            for key in ("stored", "stored_flux_replay", "recomputed"):
                self.assertTrue(side[key]["below_or_at_floor"])
                self.assertFalse(side[key]["nonpositive_internal"])
                self.assertFalse(side[key]["negative_passives"])

    def test_underflow(self):
        modified = lines.copy()
        modified[4] = modified[4].rsplit(None, 1)[0]+" -4.9406564584124654E-324"
        side = analyse(modified)["sides"]["left"]
        self.assertEqual(list(side["stored"]["negative_passives"]), ["18"])
        self.assertFalse(side["recomputed"]["negative_passives"])

    def test_corrupt(self):
        for wrong in [lines[:5], ["PEAK_FACE_LOW_ORDER 1 0.1 1"]+lines[1:],
                      lines[:3]+[lines[3].split()[0]+" "+"1 "*18]+lines[4:]]:
            with self.assertRaises(ValueError):
                analyse(wrong)

    def test_endpoint(self):
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            for i in range(16):
                (folder/f"rank_{i}.log").touch()
            target = folder/"rank_11.log"
            header = "PEAK_EINT_STAGE 12 1431 8 0 1048576 0 498929 2.58E-012 0\n"
            target.write_text(header+fixture.read_text())
            self.assertEqual(outcome(folder, 1)["status"], "reproduced_rejection")
            target.write_text(header.replace("1431", "1430")+fixture.read_text())
            with self.assertRaises(ValueError):
                outcome(folder, 1)
            target.write_text("")
            with self.assertRaises(ValueError):
                outcome(folder, 1)
            (folder/"rank_0.log").write_text("Main step=   1432\n Run completed\n")
            self.assertEqual(outcome(folder, 0)["status"], "not_reproduced_through_step_1432")

    def test_inventory(self):
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            (folder/"origin.json").write_text('{"predicted_mass": 0.003}')
            text = ("Run completed\nIC/namelist omega_b consistent:\nReading file ic8/ic_pvar_00013\n"
                    "FFTW3 CPU direct Poisson solver enabled\nRAR_QUMOND_FFT_PRECOND_V1\n")
            for i in range(8):
                text += f"RAR_GLOBAL_INVENTORY_V1stage{i} {i//4} 0.01 18 "+"0 "*17+"0.003 "+"0 "*12+"\n"
            for rank in range(16):
                thermal = "".join(f"PEAK_EINT_STAGE {rank+1} {i//7} 8 {i%7} 1048576 0 1 1e-12 0\n"
                                  for i in range(14))
                (folder/f"rank_{rank}.log").write_text((text if not rank else "")+thermal)
            self.assertEqual(gate(folder, folder)["inventories"], 8)
            (folder/"rank_15.log").write_text(thermal.replace("1e-12", "nan"))
            with self.assertRaises(ValueError):
                gate(folder, folder)


if __name__ == "__main__":
    unittest.main()
