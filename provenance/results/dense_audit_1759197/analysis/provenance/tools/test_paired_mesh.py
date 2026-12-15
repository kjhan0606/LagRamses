import unittest
import numpy as np

from paired_growth import restrict_initial
from paired_sonic import leaf_keys
from paired_mesh_audit import entropy_change, shift


class MeshTests(unittest.TestCase):
    def test_same_physical_patch(self):
        for base in (4,5,6):
            m=2**base
            x=restrict_initial({base:np.ones((m,)*3),base+1:np.full((2*m,)*3,2.)},base)
            expect=np.ones((16,)*3)
            expect[6:10,6:10,6:10]=2
            np.testing.assert_array_equal(x,expect)
            self.assertEqual(len(leaf_keys(base,base)),4032*8**(base-4))
            self.assertEqual(len(leaf_keys(base+1,base)),512*8**(base-4))

    def test_mass_weighted_entropy(self):
        cells=np.array([[s,1,i,d,d**(5./3.)] for s in (0,1) for i in range(8)
                        for d in ([1.] if s==0 else [(.5 if i<4 else 1.5)])])
        x=entropy_change(cells,1)
        self.assertAlmostEqual(x["delta_mass_weighted_lnK"],0.)
        self.assertAlmostEqual(x["final_U_over_compression_bound"],1.)
        cells[8:,4]*=3
        y=entropy_change(cells,1)
        self.assertAlmostEqual(y["delta_mass_weighted_lnK"],np.log(3.))
        self.assertAlmostEqual(y["final_U_over_compression_bound"],3.)

    def test_phase(self):
        x=np.array([1j,-1j])
        self.assertEqual(shift(-x,x)["relative_shift"],2.)
        with self.assertRaises(ValueError):
            shift(x,x*0)
