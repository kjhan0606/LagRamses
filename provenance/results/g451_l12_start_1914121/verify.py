"""Replay the archived diagnostics, without reading hydro snapshots."""
import json
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit


class Start(unittest.TestCase):
    def test_repeat(self):
        old = json.loads((HERE/"inventory.json").read_text())
        actual = audit.report(Path("/gpfs/kjhan/RAR_QUMOND/runs"), old["production_l12_l"]["prefixes"])
        self.assertEqual(old, actual)

    def test_scalar_and_vector(self):
        params = "&PHYSICS_PARAMS\n channels=2,2,3, a=.true.,b=.false.\n/\n"
        self.assertEqual(audit.group(params, "physics_params"),
                         {"channels": "2,2,3", "a": ".true.", "b": ".false."})
        with self.assertRaises(AssertionError):
            audit.group(params.replace("b=", "a="), "physics_params")

    def test_auxiliary_scalar(self):
        for model, tag, stage in [("l", 18, "after_cooling"), ("q", 19, "after_native_birth")]:
            raw = [0, .0102, tag, .2] + [0] * (tag-2) + [.003, 1700] + [0] * 11
            raw[tag+1] = .07
            data = "RAR_GLOBAL_INVENTORY_V1" + stage + " " + " ".join(map(str, raw))
            self.assertAlmostEqual(audit.inventory(data, model)[0]["fraction"], .015)
            with self.assertRaises(AssertionError):
                audit.inventory(data.replace(stage,"before_agn"), model)
            with self.assertRaises(ValueError):
                audit.inventory(data.rsplit(" ",1)[0], model)


if __name__ == "__main__":
    unittest.main()
