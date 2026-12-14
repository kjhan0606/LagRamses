import unittest

import numpy as np
from scipy.optimize import linprog

from rar_pilot_mass import fit


class PilotMass(unittest.TestCase):
    def test_negative_shell(self):
        a = fit([1,4],[0,0],[100,20],[1,1])
        self.assertAlmostEqual(a["minimum"],20.)
        self.assertAlmostEqual(a["ordering_cost"],20.)
        self.assertEqual(a["independent_ring_minimum"],0.)
        self.assertEqual(a["controlling_radii_kpc"],[1.,4.])
        np.testing.assert_allclose(a["scaled_GM_kpc_kms2"],[6400,6400])
        b = fit([1,4],[0,0],[100,20],[2,1])
        self.assertAlmostEqual(b["minimum"],15.)

    def test_global_geometry(self):
        # Ring 1 requires t <= 1. Ring 2 requires t >= 2 for no negative shell.
        a = fit([1,2],[10,5],[10,0],[1,1],(.5,2.))
        self.assertGreater(a["minimum"],0.)
        self.assertAlmostEqual(a["geometry_factor"],a["geometry_interval"][0])
        self.assertEqual(fit([1],[10],[8],[1],(.5,2.))["minimum"],0.)
        self.assertAlmostEqual(fit([1],[10],[8],[1])["minimum"],2.)
        self.assertEqual(fit([1,2],[10,5],[10,8],[1,1])["minimum"],0.)

    def test_baryon_floor_only(self):
        out = fit([1,2],[10,10],[3,12],[1,1],(.81,1.21))
        self.assertAlmostEqual(out["independent_ring_minimum"],6.)
        self.assertAlmostEqual(out["ordering_cost"],0.)

    def test_independent_linear_program(self):
        rng = np.random.default_rng(2403)
        n = 12
        for _ in range(8):
            r = np.cumsum(rng.uniform(.1,2,n))
            b,v,s = rng.uniform(15,125,(3,n))
            answer = fit(r,b,v,s,(.85,1.15))
            # Variables are nonnegative shell increments followed by t.
            matrix = np.column_stack((np.tril(np.ones((n,n)))/r[:,None],b**2))
            def feasible(e):
                return linprog(np.zeros(n+1),A_ub=np.vstack((matrix,-matrix)),
                               b_ub=np.r_[(v+e*s)**2,-np.maximum(0,v-e*s)**2],
                               bounds=[(0,None)]*n+[(.85,1.15)]).success
            self.assertTrue(feasible(answer["minimum"]+1.e-5))
            self.assertFalse(feasible(answer["minimum"]-1.e-5))
            self.assertEqual(feasible(1.),answer["feasible_at_unit_scale"])
