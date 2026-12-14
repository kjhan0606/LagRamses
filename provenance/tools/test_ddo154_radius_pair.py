import unittest
from itertools import product

import numpy as np
from scipy.optimize import linprog

from ddo154_radius_pair import coefficients,joint,TRIPLETS


class RadiusPair(unittest.TestCase):
    def test_identical_assignment_forbids_opposite_signs(self):
        w = coefficients([TRIPLETS["catalogue"]]*2)
        v,e = np.full(3,10.),np.ones(3)
        q = np.full(2,.04)
        result = joint(q,-q,v,e,w)["patterns"]
        for name,row in result.items():
            self.assertEqual(row["feasible"],name in ("N_N","Q_Q"))
        self.assertEqual(joint(q,q,v,e,w)["status"],"indistinguishable_predictions")
        with self.assertRaises(ValueError):
            joint(q,-q,v,v,w)

    def test_edge_solution_and_witness_against_lp(self):
        rng = np.random.default_rng(4154)
        w = coefficients(TRIPLETS.values())
        for _ in range(12):
            v = rng.uniform(20.,50.,3)
            e = rng.uniform(.2,3.,3)
            q,n = w@np.log10(v)+rng.uniform(-.05,.05,(2,2))
            result = joint(q,n,v,e,w)["patterns"]
            for directions in product((1,-1),repeat=2):
                sign = np.sign(q-n)*directions
                key = "_".join("Q" if d==1 else "N" for d in directions)
                fit = linprog([0.,0.,0.,-1.],A_ub=np.c_[-sign[:,None]*w,np.ones(2)],
                              b_ub=-sign*(q+n)/2,
                              bounds=list(zip(np.log10(v-e),np.log10(v+e)))+[(None,None)])
                self.assertTrue(fit.success)
                row = result[key]
                self.assertAlmostEqual(row["max_common_margin_dex"],-fit.fun,places=9)
                witness = np.array(row["speed_kms"])
                self.assertTrue(np.all(abs(witness-v)<=e+1.e-12))
                gap = sign*(w@np.log10(witness)-(q+n)/2)
                self.assertAlmostEqual(gap.min(),-fit.fun,places=9)
