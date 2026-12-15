import math
import unittest

from lcdm_g434_seed_floor import floor_limit


class SeedFloor(unittest.TestCase):
    def case(self, **kw):
        params = dict(a=.2, omega_m=.3, h0=70., boxlen_ini=10., level=10, levelmax=10, jeans_ncells=4.)
        return floor_limit(**{**params, **kw})

    def test_energy_conversion(self):
        # Explicitly step through nH, T/mu and conservative thermal energy.
        a, gamma, t2_unit = .2, 5/3, 3e5
        length = a*10*3.08e24/.7
        time = a*a*3.08e24/7e6
        rho = .3*1.88e-29*.7**2/a**3
        scale = .76*rho/1.66e-24
        p = 2*(4*length/1024/a)**2/(2*math.pi)*6.67e-8*rho*(time/length)**2
        for d in (1., 30., 1e6):
            temp = (d*scale)*p*t2_unit
            energy = temp*d/t2_unit/(gamma-1)
            threshold = energy/d*(gamma-1)*math.pi/(4/1024)**2/(3*.3*a/(8*math.pi))
            self.assertAlmostEqual(threshold/d, self.case()["minimum_jeans_to_gas"])

    def test_epoch_and_level(self):
        key = "minimum_jeans_to_gas"
        self.assertAlmostEqual(self.case(a=.1)[key]/self.case()[key], 32.)
        self.assertAlmostEqual(self.case(level=9)[key]/self.case()[key], .25)
        self.assertAlmostEqual(self.case(level=9, levelmax=9)[key]/self.case()[key], 1.)
        self.assertGreater(self.case(dr_proper=50.)[key], self.case()[key])

    def test_strict_cut(self):
        critical = self.case()["critical_jeans_ncells"]
        self.assertTrue(self.case(jeans_ncells=critical*1.01)["excluded_at_floor"])
        self.assertFalse(self.case(jeans_ncells=critical*.99)["excluded_at_floor"])

    def test_inactive(self):
        for change in (dict(jeans_ncells=-1), dict(a=0), dict(level=11), dict(hydrogen=float("nan"))):
            with self.assertRaises(ValueError):
                self.case(**change)
