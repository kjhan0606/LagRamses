import unittest

from lcdm_g434_sampling import limits


class Sampling(unittest.TestCase):
    def test_finer_mesh_keeps_quantum(self):
        def uniform(level,a):
            return limits(level,a,1.e-6,200,1.,500.,5000.,8.,40.,.01)
        x=uniform(17,1.)
        y=uniform(18,1.)
        self.assertEqual(x["threshold_gas_msun"],8*y["threshold_gas_msun"])
        self.assertEqual(y["one_quantum_nH"],8*x["one_quantum_nH"])
        self.assertAlmostEqual(y["gas_only_refinement_nH"]/y["one_quantum_nH"],40.)
        self.assertGreater(y["max_quanta_at_threshold"],0)
        self.assertEqual(uniform(21,1.)["max_quanta_at_threshold"],0)

    def test_expansion(self):
        def high_z(a):
            return limits(12,a,1.e-6,200,1.,500.,5000.,8.,40.,.01)
        x,y=high_z(.01),high_z(.02)
        self.assertAlmostEqual(x["threshold_nH"],200.)
        self.assertAlmostEqual(x["threshold_gas_msun"],y["threshold_gas_msun"])
        self.assertAlmostEqual(x["one_quantum_nH"],8*y["one_quantum_nH"])
        self.assertEqual(high_z(.5)["threshold_nH"],1.)
