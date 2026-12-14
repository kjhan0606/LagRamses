import json
import unittest
import numpy as np
from scipy.sparse import eye

from ngc1744_beam_null import RADII
from ngc1744_separation import separate, forecast


class SeparationTest(unittest.TestCase):
    def test_correlated_single_pair(self):
        cov = np.array([[1.,.8],[.8,1.]])
        gap = np.array([2.,-1.])
        result = separate([gap],[[0.,0.]],cov)
        w = np.array(result["weights"])
        self.assertAlmostEqual(w@cov@w,1.)
        self.assertAlmostEqual(result["lower_at_unit_noise"],np.sqrt(gap@np.linalg.solve(cov,gap)))

    def test_interior_solution(self):
        result = separate([[3.,-2.],[3.,5.]],[[1.,0.],[0.,1.]],np.eye(2))
        self.assertAlmostEqual(result["lower_at_unit_noise"],2.,places=5)
        self.assertAlmostEqual(result["upper_at_unit_noise"],2.,places=5)
        self.assertEqual(result["status"],"bounded")

    def test_independent_flow_erases_gap(self):
        result = separate([[2.],[5.]],[[1.],[4.]],[[1.]])
        self.assertEqual(result["cold_at_unit_noise"],1.)
        self.assertLess(result["upper_at_unit_noise"],1.e-6)
        self.assertEqual(result["weights"],[0.])

    def test_no_inverse(self):
        self.assertEqual(separate([[]],[[]],np.empty((0,0)))["status"],"no_common_triplets")
        self.assertEqual(separate([[2.]],[[1.]],[[0.]])["status"],"singular_or_ill_conditioned")

    def test_common_support(self):
        rows = [dict(morphology="resolved",control=model,sigma_kms=s,radial_kms=0.,
                     middle_kpc=mid,smoothed_gap_los_kms=None if s and i==2 and model=="nfw" else 1.,
                     qumond_smoothed_los_kms=2.,control_smoothed_los_kms=1.)
                for model in ("nfw","local") for s in (0.,5.)
                for i,mid in enumerate(RADII[2:-2])]
        points = np.indices((13,22)).reshape(2,-1).T*4.
        result = forecast(rows,points,eye(286,format="csr"),np.ones(286,bool),np.eye(2))
        self.assertEqual(len(result["triplets_kpc"]),8)
        self.assertEqual(len(result["results"]),4)
        for row in result["results"]:
            self.assertEqual(row["decision"]["status"], "conditional")
            self.assertTrue(all("decision" in f for f in row["reoptimized"]))
        self.assertTrue(all(len(r["weights"])==8 for r in result["results"]))
        json.dumps(result,allow_nan=False)


class DecisionTest(unittest.TestCase):
    def test_midpoint_and_worst_noise(self):
        from statistics import NormalDist
        from ngc1744_separation import decision
        # The closest means are 8 and 2. A unit flow can move each by 1.
        q, c = np.array([[10.], [8.]]), np.array([[2.], [-1.]])
        matrix = np.array([[[[.6,.8]]]])
        cov = {"beam":np.array([[4.]]), "independent":np.eye(1)}
        for scale in (1.,3.):
            d = decision(q,c,matrix,[scale],cov,1.)
            self.assertEqual(d["qumond_above_kms"],5.*scale)
            sd = 2*scale*d["max_pixel_sd_kms_for_5pct_error"]
            self.assertAlmostEqual(NormalDist(7*scale,sd).cdf(5*scale),.05)
            self.assertAlmostEqual(NormalDist(3*scale,sd).cdf(5*scale),.95)
        self.assertEqual(decision(q,c,matrix,[1.],cov,3.)["status"],"abstain")
        self.assertEqual(decision(q,c,matrix,[0.],cov,0.)["status"],"abstain")
