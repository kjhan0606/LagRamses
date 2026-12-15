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


class Stencil(TestCase):
    def test_diagonal_hole_and_edge(self):
        from lcdm_g434_displaced import clearance, stencil_margin
        mask = np.ones((9,9,9))
        xyz = np.array([[[4,4,4],[0,0,0]]])
        delta = np.zeros_like(xyz,dtype=float)
        def check():
            return stencil_margin(clearance(mask),[0,0,0],xyz,delta,16).tolist()
        self.assertEqual(check(),[[3,0]])
        mask[5,5,5] = 0
        self.assertEqual(check(),[[-1,0]])
        delta[0,0,0] = -0.01
        delta[0,1,2] = -0.01
        self.assertEqual(check(),[[0,-1]])

    def test_periodic_lookup(self):
        from lcdm_g434_displaced import stencil_margin
        xyz = np.array([[[7,3,3]]])
        dist = np.ones((8,8,8),dtype=int)
        dist[4,4,0] = -1
        self.assertEqual(stencil_margin(dist,[0,0,0],xyz,xyz*0,8).item(),-1)
