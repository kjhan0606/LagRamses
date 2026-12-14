import unittest

import numpy as np

from lcdm_g434_convergence import compare
from lcdm_g434_mode_pairs import metrics


class SignedTest(unittest.TestCase):
    def test_persistent_reversal(self):
        amp = dict(gas_density=np.array([1.,2.]),cdm_density=np.array([2.,3.]),
                   gas_velocity=np.array([-3.,5.]),cdm_velocity=np.array([2.,6.]))
        phase = np.array([2+3j,1-4j])
        weights = np.array([1.,2.])
        old = {k:a*phase for k,a in amp.items()}
        for key in ("gas_velocity","cdm_velocity"):
            old[key] *= -1
        new = {k:a*.5 for k,a in old.items()}
        for key in ("gas_velocity","cdm_velocity"):
            self.assertAlmostEqual(metrics(new[key],old[key]*.5,weights)["gain"],1.)
            self.assertAlmostEqual(compare(new,amp,weights)[key]["gain"],-1.)
        self.assertAlmostEqual(compare(new,amp,weights)["cdm_density"]["gain"],1.)

    def test_zero_reference(self):
        with self.assertRaises(ValueError):
            compare({},dict(gas_density=np.zeros(1)),np.ones(1))
