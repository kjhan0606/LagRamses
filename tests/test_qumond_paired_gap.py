import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from check_qumond_cosmo_step import paired_gap, write_inputs


class PairedGap(unittest.TestCase):
    def test_common_error(self):
        n = np.ones(2)
        q = np.array([2.,4.])
        report = paired_gap(np.array([.75,.25]),q,n,q+7,n+7)
        self.assertAlmostEqual(report["fine_gap"],np.sqrt(3))
        self.assertEqual(report["gap_change"],0.)
        self.assertEqual(report["newtonian_step_change"],7.)

    def test_reversal(self):
        q = np.array([[3.,4.],[0.,0.]])
        n = np.zeros_like(q)
        w = np.array([.25,.75])
        report = paired_gap(w,q,n,n,q)
        self.assertEqual(report["gap_cosine"],-1.)
        self.assertEqual(report["change_over_fine_gap"],2.)
        self.assertIsNone(paired_gap(w,q,n,n,n)["change_over_fine_gap"])

    def test_namelists(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_inputs(root,cooling=True,paired=True)
            for model in ("newtonian","qumond"):
                full = (root/model/"effective.nml").read_text()
                half = (root/(model+"_half")/"effective.nml").read_text()
                self.assertIn(" use_mond=."+str(model=="qumond").lower()+".",half)
                self.assertIn(" cooling=.true.",half)
                self.assertIn(" nstepmax=4",half)
                self.assertEqual(full.replace(" nstepmax=2"," nstepmax=4"),half)
