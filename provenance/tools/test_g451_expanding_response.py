"""Analytic expansion checks independent of the G451 data."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from g451_expanding_response import AI, weights


class ExpansionTest(unittest.TestCase):
    def test_matter_dominated(self):
        # Integrate x**p for the specified physical acceleration.
        end = 1.4
        nodes, w = weights(AI*end, 1., 0., 0., 12)
        dt = 2.*(end**1.5-1.)/3.
        for p in (0., -1., -2.):
            def primitive(n):
                return np.log(end) if n == 0 else (end**n-1.)/n
            exact = 4.*(primitive(2+p)-primitive(2.5+p)/end**.5)/dt**2
            self.assertAlmostEqual(w @ (nodes**p), exact, places=11)

    def test_integrate_peculiar_momentum(self):
        # An independent solution for z(x) = integral v dt/x,
        # dv/dt + H v = cos(x). Start at rest.
        om, ol, ok = .3, .65, .05
        end = 1.65
        def ode(x, state):
            time, v, z = state
            h = np.sqrt(om/x**3+ok*AI/x**2+ol*AI**3)
            dt = 1./(x*h)
            return dt, dt*(np.cos(x)-h*v), dt*v/x
        sol = solve_ivp(ode, [1., end], [0.]*3, rtol=1.e-12, atol=1.e-14)
        self.assertTrue(sol.success)
        dt, v, z = sol.y[:, -1]
        x, w = weights(AI*end, om, ol, ok, 12)
        self.assertAlmostEqual(w @ np.cos(x), 2*z/dt**2, places=10)

    def test_short_time_limit(self):
        x, w = weights(AI*1.000001, .1, .9, 0., 4)
        self.assertTrue(np.all((x > 1.) & (x < 1.000001)))
        self.assertAlmostEqual(w.sum(), 1., places=5)

    def test_invalid_epoch(self):
        for a in (.009, AI, np.nan):
            with self.assertRaises(ValueError):
                weights(a, .3, .7, 0., 4)
