from itertools import product
import unittest

import numpy as np

from ddo154_projection_check import ANCHORS,GRIDS,NODES,audit,contrasts,shifts


def weights():
    x = np.log10(NODES[2:9])
    return np.linalg.qr(np.vander(x,3),mode="complete")[0][:,3:5].T


class Controls(unittest.TestCase):
    def test_leakage(self):
        w = weights()
        x = np.log10(NODES/210.)
        q,n = 40*10**(.3*x-.15*x*x),35*10**(-.1*x+.05*x*x)
        mat = np.eye(12)[2:9]
        np.testing.assert_allclose(contrasts(mat,w,q,n),0.,atol=1e-12)
        mat[3] = (mat[3]+mat[2])*.5
        a = contrasts(mat,w,q,n)
        self.assertGreater(np.linalg.norm(a[1]),.001)
        np.testing.assert_allclose(a[[0,3,7]],0.,atol=1e-12)
        np.testing.assert_allclose(a[4]-a[5],a[6],atol=1e-12)
        q[5] *= 1.1
        b = contrasts(mat,w,q,n)
        self.assertGreater(np.linalg.norm(b[3]),.001)
        np.testing.assert_allclose(contrasts(mat,w,n,q)[[0,1,2,3,6,7]],-b[[0,1,2,3,6,7]],atol=1e-12)
        np.testing.assert_allclose(contrasts(mat,w,2*q,3*n),b,atol=1e-12)
        with self.assertRaises(ValueError):
            contrasts(-mat,w,q,n)

    def test_axes(self):
        values = np.broadcast_to(np.array([[0,3,4,9],[1,3,5,6]])[:,:,None,None],(2,4,8,2))
        row = shifts(values)
        for name,value in dict(reference=5,mesh_early=2,mesh_late=2,sky_max_abs=3,
                               box=3,minimum=0,maximum=9).items():
            np.testing.assert_equal(np.asarray(row[name]),value)

    def test_screen(self):
        a = np.zeros((2,4,8,2))
        a[:,:,1] = [1.,-1.]
        self.assertEqual(shifts(a)["clears_controls_and_shifts"],[True,True])
        a[0,0,1,0] = -.1
        a[1,2,6,1] = 1.01
        self.assertEqual(shifts(a)["clears_controls_and_shifts"],[False,False])
        a[0,0,1,0] = 3.
        self.assertFalse(shifts(a)["clears_controls_and_shifts"][0])

    def test_full_grid(self):
        files = ("natural","robust")
        models = [dict(model=name,box_kpc=b,mesh=g,pressure=p,stream_kms=NODES**.5)
                  for name,p,(b,g) in product(("qumond",*ANCHORS),(False,True),GRIDS)]
        rows = [dict(file=f,inc_deg=i,pa_deg=a,height_kpc=h,pixel_arcsec=s,
                     response=dict(transfer=np.eye(12)[2:9],models=models))
                for f,i,a,h,s in product(files,(64.,67.9),(223.1,226.1,229.1),(.2,.65),(1.5,.75))]
        self.assertEqual(len(audit(rows,weights(),files)["pairs"]),96)
        with self.assertRaises(ValueError):
            audit([rows[0],rows[0]],weights(),files)
        with self.assertRaises(ValueError):
            audit([],weights(),files)
