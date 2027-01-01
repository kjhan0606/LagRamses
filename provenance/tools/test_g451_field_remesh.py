import unittest
import numpy as np
from g451_field_remesh import changes


class Regrid(unittest.TestCase):
    def setUp(self):
        self.fields = np.zeros((7,10))
        self.fields[:,0] = [1,1,1,1,2,2,2]
        self.fields[:,1] = [1,2,2,2,3,3,3]
        self.fields[:,2] = [10,10,11,11,11,14,14]
        self.fields[:,9] = [1,2,2.1,2.1,4.2,4.2,4.2]
        self.begin = np.array([[1,1,1,1,10],[2,2,1,2,11],[3,3,1,3,14]])
        self.end = np.array([[1,1,2,1,0],[2,2,3,1,0]])
        self.grid = np.array([[1,2,10,11],[2,3,11,14]])

    def measure(self):
        return changes(self.fields,self.begin,self.end,self.grid,1,3)

    def test_separate_clocks(self):
        result = self.measure()
        self.assertEqual(result['changed_leaf_counts'],2)
        self.assertAlmostEqual(result['time_advance']['max_abs_fraction'],1.)
        self.assertAlmostEqual(result['regrid']['max_abs_fraction'],.05)
        self.assertEqual(result['refresh']['max_abs_fraction'],0.)

    def test_reject_mixed_mesh_or_time(self):
        for row,col in [(1,1),(2,2),(4,0),(3,2)]:
            self.fields[row,col] += 1
            with self.assertRaises(AssertionError):
                self.measure()
            self.fields[row,col] -= 1
        self.fields = self.fields[:-1]
        with self.assertRaises(ValueError):
            self.measure()
