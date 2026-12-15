import json
import unittest

import numpy as np
from paired_composite import audit,reconstruct,topology


class Composite(unittest.TestCase):
    def test_exact_wave(self):
        # ++-- has constant |normal gradient| on every nonzero x face.
        n = 8
        xyz = np.indices((n,)*3).reshape(3,-1).T
        x = xyz[:,0]
        rows = np.zeros((len(x),13))
        rows[:,1] = 3
        rows[:,2:5] = (xyz+.5)/n
        rows[:,5] = 1/n
        phi = np.where(x%4<2,1.,-1.)/1024
        delta = -2*n**2*phi
        rows[:,6] = 1+delta
        rows[:,7] = phi
        for factor in (1.,3.):
            a0 = 2*n/1024*factor*(factor-1)
            rows[:,8] = factor*phi
            rows[:,9] = (factor-1)*delta
            rows[:,10] = -factor*n*(np.roll(phi.reshape((n,)*3),-1,0)-
                                     np.roll(phi.reshape((n,)*3),1,0)).ravel()/2
            result = audit(rows,1.,a0)
            json.dumps(result,allow_nan=False)
            self.assertLess(max(result["relative_l2"].values()),1.e-13)
        for column,label in ((9,"phantom"),(8,"total"),(10,"force"),(6,"newton")):
            bad = rows.copy()
            bad[:,column] *= -1
            with self.assertRaisesRegex(ValueError,label):
                audit(bad,1.,a0)

    def test_refinement(self):
        parts = []
        for lev in (4,5):
            n = 2**lev
            xyz = np.indices((n,)*3).reshape(3,-1).T
            xyz = xyz[np.all((xyz>=3*n//8)&(xyz<5*n//8),axis=1)==(lev==5)]
            rows = np.zeros((len(xyz),13))
            rows[:,1],rows[:,2:5],rows[:,5] = lev,(xyz+.5)/n,1/n
            parts.append(rows)
        rows = np.vstack(parts)
        np.random.default_rng(9).shuffle(rows)
        l,r,axis,area = topology(rows)
        mixed = rows[l,1]!=rows[r,1]
        self.assertEqual(mixed.sum(),384)
        self.assertEqual(area[mixed].sum(),6/16)
        for side in (l,r):
            for d in range(3):
                use = axis==d
                np.testing.assert_array_equal(np.bincount(side[use],area[use]),rows[:,5]**2)

        # Periodic triangular potential, with both cusps on coarse cell centres.
        # The field is linear through every mixed face, including tangential ones.
        phase = (16*rows[:,2]-3.5)%16
        slope = 1/128
        phi = np.minimum(phase,16-phase)*slope/16
        delta = 32*slope*((phase==0).astype(float)-(phase==8))
        rows[:,6] = 1+delta
        rows[:,7] = phi
        rows[:,8] = 2*phi
        rows[:,9] = delta
        rows[:,10] = np.where(delta!=0,0,np.where(phase<8,-2*slope,2*slope))
        result = audit(rows,1.,2*slope)
        self.assertEqual(result["interface_faces"],384)
        self.assertLess(max(result["relative_l2"].values()),1.e-13)
        for lev,count in ((4,96),(5,296)):
            region = result["regions"][f"level{lev}_interface"]
            self.assertEqual(region["leaves"],count)
            self.assertLess(region["phantom_rms"],1.e-13)

        # A transverse external field preserves the constant x-face boost
        # when a0 is rescaled by the same factor as the field magnitude.
        ext = np.array([0.,.75*slope,0.])
        checked,gn,gq,_ = reconstruct(rows,1.,2.5*slope,ext)
        self.assertLess(max(checked["relative_l2"].values()),1.e-12)
        np.testing.assert_allclose(gn,.5*rows[:,10:13],atol=1.e-15)
        np.testing.assert_allclose(gq,rows[:,10:13],atol=1.e-15)

        report,_,_,_,change = reconstruct(rows,1.,2.5*slope,ext,split_external=True)
        zero_factor = .5*(1+np.sqrt(1+4*2.5))
        np.testing.assert_allclose(change,(2-zero_factor)*gn,atol=2.e-12)
        self.assertLess(report["external_source_relative_residual"],1.e-9)
        report,_,_,_,change = reconstruct(rows,1.,2*slope,np.zeros(3),split_external=True)
        np.testing.assert_array_equal(change,0.)
        self.assertIsNone(report["external_source_relative_residual"])
