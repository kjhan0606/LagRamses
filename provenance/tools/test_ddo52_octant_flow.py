import unittest
import numpy as np
from scipy.sparse import eye, csr_matrix

from ddo52_octant_flow import design, fit


class Flow(unittest.TestCase):
    def test_alias_and_known_norm(self):
        r = np.array([36.,72.,108.])
        theta = np.arange(8)*np.pi/4
        inc = np.pi/3
        signal = 7.+np.outer([0.,2.,0.],np.cos(4*theta)).ravel()
        low,high = [fit(design(eye(24,format="csr"),r,theta,inc,r,m),signal) for m in (2,3)]
        self.assertAlmostEqual(low["max_abs_residual_kms"],2.)
        self.assertAlmostEqual(low["joint_rms_kms"],0.)
        self.assertAlmostEqual(high["max_abs_residual_kms"],0.)
        self.assertAlmostEqual(high["systemic_kms"],7.)
        # v_phi = c cos(3 theta), v_R = -c sin(3 theta) produces c cos(4 theta).
        self.assertAlmostEqual(high["knot_vector_rms_kms"][1],2./np.sin(inc))

    def test_beam_and_radial_interpolation(self):
        rng = np.random.default_rng(92)
        knots = np.array([36.,72.,108.])
        r = np.array([20.,54.,90.,130.])
        theta = np.arange(16)*np.pi/8
        inc = .85
        w = rng.uniform(size=(24,64))
        w /= w.sum(axis=1)[:,None]
        a = design(csr_matrix(w),r,theta,inc,knots,2)
        los = np.outer([1.,2.,4.,5.],np.sin(inc)*np.sin(theta)*np.sin(2*theta))
        np.testing.assert_allclose(a[:,7::8]@[1.,3.,5.],w@los.ravel(),atol=1e-13)
        row = fit(a,17.+w@los.ravel())
        self.assertLess(row["max_abs_residual_kms"],1e-10)
        self.assertLessEqual(row["joint_rms_kms"],np.sqrt(35./6)+1e-10)
        with self.assertRaises(ValueError):
            design(csr_matrix(w*2),r,theta,inc,knots,2)

    def test_free_rotation_removes_symmetric_offset(self):
        from ddo52_octant_flow import streaming
        r = np.array([36.,72.,108.])
        theta = np.arange(8)*np.pi/4
        signal = 9.+np.outer([1.,-3.,2.],np.sin(.8)*np.cos(theta)).ravel()
        signal[8:16] -= .75*np.cos(4*theta)
        out = streaming(eye(24,format="csr"),r,theta,.8,r,signal)
        self.assertGreater(out["fixed_m1_to_2"]["joint_rms_kms"],1.)
        row = out["free_rotation_m1_to_2"]
        np.testing.assert_allclose(row["rotation_shifts_kms"],[1.,-3.,2.])
        self.assertAlmostEqual(row["joint_rms_kms"],0.)
        self.assertAlmostEqual(row["residual_bend_kms"],-.75)
        self.assertAlmostEqual(out["free_rotation_m1_to_3"]["residual_bend_kms"],0.)
