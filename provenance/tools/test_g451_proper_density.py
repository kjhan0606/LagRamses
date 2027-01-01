import unittest
import numpy as np

from g451_proper_density import average, changes, measure_pair, STRIDE


class DensityTest(unittest.TestCase):
    def setUp(self):
        self.data = {m+i:np.ones((3, STRIDE)) for m in "lq" for i in "01"}
        self.inner = np.array([True,False,False])
        self.expansion = {"l":2., "q":2.}
        self.mean = {"l":.01, "q":.01}

    def measure(self):
        return measure_pair(self.data,self.inner,self.expansion,self.mean)

    def test_mass_without_physical_gain(self):
        self.data["l1"] *= 2.
        row = self.measure()["scales"][12]["full"]["l"]
        self.assertEqual(row["mass_gain"],3*STRIDE)
        self.assertEqual(row["proper_gain"],0)
        self.assertEqual(row["proper_mean_ratio"],.25)
        self.assertEqual(row["peak_fraction_of_sf_density_cut"],.01)

    def test_shared_support(self):
        self.data["q0"][0,0] = np.nan
        self.data["l1"][0,1] = 99.
        result = self.measure()
        self.assertEqual(result["omitted_rows"],[0])
        for row in result["scales"].values():
            self.assertIsNone(row["inner"])
            self.assertEqual(row["full"]["l"]["peak_proper_ratio"],.125)

    def test_overlap_and_dilution(self):
        self.data["l1"][0,0:2] = 9.
        self.data["q1"][0,1:3] = 10.
        levels = self.measure()["scales"]
        self.assertEqual(levels[12]["inner"]["l"]["proper_gain"],2)
        self.assertEqual(levels[12]["inner"]["proper_gain_both"],1)
        self.assertEqual(levels[11]["inner"]["l"]["proper_gain"],0)
        self.assertAlmostEqual(levels[12]["inner"]["q"]["final_mass_fraction_proper_gain"],
                               20./(STRIDE+18))

    def test_volume_equality_and_hydrogen_cut(self):
        row = changes(np.ones(2), np.array([8.,16.]),2.,.001)
        self.assertEqual(row["proper_gain"],1)
        self.assertEqual(row["near_equal_proper"],1)
        self.assertAlmostEqual(row["peak_fraction_of_sf_density_cut"],.016)

    def test_coarsen_spatial_neighbors(self):
        cubes = np.zeros((2,4,4,4))
        cubes[0,:2,2:,:2]=3.
        cubes[1,3,3,3]=8.
        target = np.zeros((2,2,2,2))
        target[0,0,1,0],target[1,1,1,1] = 3.,1.
        np.testing.assert_array_equal(average(cubes),target)

    def test_no_coverage_or_invalid_density(self):
        for value in (np.nan,0.,np.inf,-.5):
            self.data["l0"].fill(value)
            with self.assertRaises(ValueError):
                self.measure()
