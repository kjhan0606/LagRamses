import unittest
import numpy as np
from g451_axis_history import classify, transitions
from g451_deformation import manufactured


class EvolutionTest(unittest.TestCase):
    def test_affine_flows(self):
        manufactured()

    def test_axis_vs_volume(self):
        waves = np.array([[-1.,1.,2.],[-2.,-.5,1.],[-3.,-2.,-1.],[0.,0.,0.]])
        states, report = classify(waves, waves.sum(axis=1))
        self.assertEqual(states.tolist(),[1,3,7,0])
        self.assertEqual(report["counts"],[1,1,1,1])
        self.assertEqual(report["volume_contracting"],2)
        with self.assertRaises(AssertionError):
            classify(waves,np.zeros(4))

    def test_offsets_need_same_site(self):
        left = np.zeros((4096,3),np.uint8)
        right = left.copy()
        left[1] = [1,0,0]
        left[256] = [7,7,7]
        left[16] = [1,1,1]
        right[1] = 255
        right[256] = [7,3,1]
        right[16] = [0,1,1]
        right[2] = [7,7,7]
        report = transitions(left,right,np.array([[5,6,7]]))
        self.assertEqual(report["common"],4095)
        self.assertEqual(report["all_offsets_both_epochs"]["any_axis"],1)
        self.assertEqual(report["all_offsets_both_epochs"]["shrinking_volume"],0)
        subset = report["selected_by_one_cell_z39"]
        self.assertEqual(subset['lost_coverage'],1)
        self.assertEqual(subset['sites'][0],dict(xyz=[81,96,112], z39=[1,0,0], z29=None))
        self.assertEqual(subset['sites'][1]['xyz'], [80,97,112])
        self.assertEqual(subset['sites'][2]['xyz'], [80,96,113])

    def test_empty_and_partial(self):
        old = np.zeros((4096,3),np.uint8)
        other = old.copy()
        xyz = np.array([[2,3,4]])
        self.assertEqual(transitions(old,other,xyz)["selected_by_one_cell_z39"]["sites"],[])
        other[0,1] = 255
        with self.assertRaises(ValueError):
            transitions(old,other,xyz)
        with self.assertRaises(ValueError):
            transitions(old,old+255,xyz)
