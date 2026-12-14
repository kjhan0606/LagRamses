"""Tests of initial-mesh and density-floor comparisons without launching RAMSES."""
from copy import deepcopy
from pathlib import Path
import unittest

from lcdm_compare_start_density_floors import initial_leaves, paired_budget
from lcdm_g434_density_floor_summary import summarize, LEVELS


class EpochTest(unittest.TestCase):
    def test_archived_mesh_before_evolution(self):
        path = Path(__file__).resolve().parents[1]/'results/lcdm_g434_density_reader_1595548/run.log'
        log = path.read_text()
        leaves = initial_leaves(log, LEVELS)
        self.assertEqual(leaves[12], 46076200)
        self.assertEqual(leaves[11], 8*884114-5759525)
        with self.assertRaises(ValueError):
            summarize(log, allow_legacy=True, expected_redshift=99)
        with self.assertRaises(ValueError):
            initial_leaves(log.replace('5759525 grids','9000000 grids'), LEVELS)

    def test_repeated_passes(self):
        header = """aexp= 0.02 H0= 67.36 km s-1 Mpc-1
omega_m= 0.315 omega_l= 0.685
box size= 25 h-1 Mpc
"""
        record = """[RAR_IC_DENSITY] level=8 dfact=1 minimum=-0.1 floor=0.01 active_floored=2 leaf_floored=2
[RAR_IC_DENSITY_DETAIL] level=8 active_nonpositive=1 leaf_nonpositive=1 active_nonfinite=0 leaf_nonfinite=0 active_added_mass_code=7e-9 leaf_added_mass_code=7e-9
"""
        later = summarize(header+record*2, expected_redshift=49, levels=(8,))
        earlier = summarize(header.replace('0.02','0.01')+record.replace('7e-9','6.7e-9'),
                            expected_redshift=99, levels=(8,))
        for report in (later,earlier):
            report['levels'][0]['initial_leaves'] = 8**8
        delta = paired_budget(later,earlier)
        self.assertAlmostEqual(delta['added_mass_change_msun']/later['mass_unit_msun'], -3e-10, places=18)
        self.assertEqual(delta['levels'][0]['floored_change'],0)
        earlier['levels'][0]['initial_leaves'] -= 1
        with self.assertRaises(ValueError):
            paired_budget(later,earlier)

    def test_bounds_are_not_masses(self):
        row = dict(level=8,initial_leaves=8**8,leaf_floored=5)
        low = dict(status='legacy_bounds_only',levels=[row])
        high = deepcopy(low)
        high['levels'][0]['leaf_floored'] = 0
        result = paired_budget(low,high)
        self.assertIsNone(result['added_mass_change_msun'])
        self.assertEqual(result['levels'][0]['floored_change'],-5)
