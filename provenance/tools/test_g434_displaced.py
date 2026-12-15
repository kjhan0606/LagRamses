from unittest import TestCase
import numpy as np
from lcdm_g434_displaced import membership, targets


class Displacement(TestCase):
    def test_wrap_and_axes(self):
        mask = np.zeros((2,3,4))
        mask[1,2,0] = 1
        pos = np.array([[7,4,3],[0,4,3],[0,4,3]])
        raw = np.array([[1,0,0],[-1,0,0],[0,-1,0]])
        got,_ = targets(pos,raw,8,8)
        inside, marked = membership(mask,[0,2,2],got,8)
        self.assertEqual(inside.tolist(),[True,False,True])
        self.assertEqual(marked.tolist(),[True,False,False])

    def test_negative_floor(self):
        got,_ = targets(np.array([[0]]),np.array([[-.51]]),8,8)
        self.assertEqual(got.item(),-1)
        with self.assertRaises(ValueError):
            targets(np.array([[0]]),np.array([[np.nan]]),8,8)
