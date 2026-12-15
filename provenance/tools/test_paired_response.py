import tempfile
import unittest
from pathlib import Path

import numpy as np

from paired_response import HUBBLE_MYR, clocks, components, elapsed_myr, response


def fixture():
    result = {}
    for branch in ("lcdm", "newtonian", "qumond"):
        a = [.02, .0201 if branch == "lcdm" else .0202]
        result[branch] = dict(records=[dict(a=x) for x in a], gas_step=dict(a=a))
    return result


class ResponseTests(unittest.TestCase):
    def test_matter_clock(self):
        expected = HUBBLE_MYR*2/3*(.021**1.5-.02**1.5)
        self.assertAlmostEqual(elapsed_myr(.02, .021, 1., 0.), expected)
        self.assertLess(clocks(fixture())["lcdm_to_qumond_duration"], .5)
        with self.assertRaises(ValueError):
            elapsed_myr(.02, .02, 1., 0.)

    def test_epoch_mismatch(self):
        data = fixture()
        data["qumond"]["gas_step"]["a"][1] += .00001
        with self.assertRaises(AssertionError):
            clocks(data)

    def test_signed_response(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            data = fixture()
            init = np.zeros((2, 7))
            init[:, 1] = [4, 5]
            init[:, 5] = [1/16, 1/32]
            ends = {}
            for branch, rho in (("qumond", 2.), ("newtonian", 1.)):
                run = root/branch/"run"
                run.mkdir(parents=True)
                rows = np.zeros((4, 17))
                rows[:, :3] = [[0, 2, 5], [1, 1, 4], [0, 1, 4], [1, 2, 5]]
                rows[:, 3] = [1, rho, 1, rho]
                rows[:, 4] = rho
                rows[:, 5] = .5
                if branch == "qumond":
                    rows[:, 6] = [8, -4, 4, -4]
                    rows[:, 9] = [2, 4, 2, 6]
                rows[:, 13] = rows[:, 9]+rows[:, 3]*rows[:, 5]*rows[:, 6]
                np.savetxt(run/"gravity_kicks_00000.tsv", rows)
                ends[branch] = dict(peculiar_velocity=rows[[1, 3], 13:16]/rho)
            data["gas_only_rms_gap_code_units"] = dict(peculiar_velocity=1/3)
            out = response(root, data, init, ends)
            unit = out["endpoint_unit_kms"]
            budgets = out["qumond_minus_newtonian_by_level"]
            self.assertAlmostEqual(budgets["all"]["rms_kms"]/unit, 1/3)
            self.assertEqual(budgets["4"]["rms_kms"], 0)
            self.assertAlmostEqual(budgets["5"]["gram_kms2"][1][2]/unit**2, -4)
            self.assertAlmostEqual(np.sum(budgets["all"]["gram_kms2"])/unit**2, 1/9)
            rows[2, 5] *= 2
            with self.assertRaises(AssertionError):
                components(rows, ends["qumond"]["peculiar_velocity"])
