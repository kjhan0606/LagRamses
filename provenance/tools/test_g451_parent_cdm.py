"""Check the total Newtonian source and both fixed-source frames."""
import json
import unittest

import numpy as np

from g451_parent_cdm import force_rows, newtonian_total
from g451_parent_ring_forces import solve_samples


class ParentCDMTest(unittest.TestCase):
    def test_same_source_recovers_each_radial_frame_and_newtonian_linearity(self):
        n = 16
        angle = 2*np.pi*(np.arange(n)+.5)/n
        profile = np.cos(angle[:, None, None])+.2*np.sin(angle[None, :, None])
        gas = np.broadcast_to(1.e8*(2+profile), (n,)*3)
        dark = 5*gas
        scale = 4.e-22
        radial = np.array([[[-1., 0., 0.], [1., 0., 0.]]])
        geometry = {
            "l": (np.array([[.18, .43, .42], [.06, .43, .42], [.30, .43, .42]]), radial),
            "q": (np.array([[.68, .43, .42], [.56, .43, .42], [.80, .43, .42]]), radial),
        }
        gas_gravity, _ = solve_samples(gas, scale, geometry)
        total, residual = newtonian_total(gas, dark, scale, geometry)
        self.assertLess(residual, 1.e-10)
        for frame in geometry:
            np.testing.assert_allclose(total[frame], 6*gas_gravity[frame]["newtonian"], rtol=1.e-10)
        native = {frame: [dict(radius_physical_kpc=8., inward_force_median_m_s2=0.,
                               cell_width_physical_min_median_max_kpc=[1., 2., 3.],
                               azimuths_in_center_leaf=0)] for frame in geometry}
        rows = json.loads(json.dumps(force_rows(gas_gravity, gas_gravity, total, native, 4.), allow_nan=False))
        l,q = (rows[key][0]["inward_median_m_s2"] for key in ("l","q"))
        for values in (l,q):
            self.assertEqual(values["qumond_lcdm_gas"], values["qumond_qumond_gas"])
            self.assertAlmostEqual(values["newtonian_gas_and_cdm"]/values["newtonian_lcdm_gas"], 6.)
        self.assertLess(l["newtonian_lcdm_gas"]*q["newtonian_lcdm_gas"], 0.)


if __name__ == "__main__":
    unittest.main()
