"""Small deterministic tests of vector conventions and time sampling."""
import unittest

import numpy as np

from g451_paired_force import measure
from g451_torque import Torque, axial, budget, close


class Tests(unittest.TestCase):
    def test_origin_frame_and_chunking(self):
        p = np.array([[1., 2., 0.], [-1., 0., 1.], [0., 1., 1.], [2., 1., -1.]])
        v = np.roll(p, 1, axis=1)
        g = np.roll(p, 2, axis=1)
        w = np.array([1., 2., 3., 4.])
        for shift in (0., 2.):
            obs = Torque("q")
            for s in (slice(0, 1), slice(1, 4)):
                obs.accumulate(p[s]+shift, v[s]-5*shift, g[s]+3*shift, w[s])
            mean = lambda x: np.average(x, axis=0, weights=w)
            x = p-mean(p)
            _, _, xu, xg = obs.centred()
            close(axial(xu), mean(np.cross(x, v-mean(v))), atol=1.e-13)
            close(axial(xg), mean(np.cross(x, g-mean(g))), atol=1.e-13)
            obs.field(8, "total", x*w[:, None]/w.sum(), g+10)
            close(obs.fields["8_total"], axial(xg), atol=1.e-13)
            obs.field(8, "gas", x*w[:, None]/w.sum(), -2*x+20)
            close(obs.fields["8_gas"], 0., atol=1.e-13)

    def test_orientation(self):
        obs = Torque("l")
        obs.field(8, "total", np.array([[1., 0, 0], [-1., 0, 0]]),
                  np.array([[0., 1, 0], [0., -1, 0]]))
        close(obs.fields["8_total"], [0., 0., 2.])

    def test_unchanged_force(self):
        rng = np.random.default_rng(142)
        data = rng.random((5, 8, 8, 8))
        data[0:2] /= 8**3
        data[2:] *= data[1]
        for dm in (rng.random((8, 8, 8)), None):
            obs = Torque("q" if dm is None else "l")
            args = (data, dm, .1, .7, 1.)
            original = measure(*args)
            self.assertEqual(measure(*args, observer=obs), original)
            self.assertEqual(len(obs.fields), 2 if dm is None else 3)
            if dm is not None:
                close(obs.fields["8_cdm"]+obs.fields["8_gas_newton"], obs.fields["8_total"],
                      rtol=1.e-10, atol=1.e-16)

    def test_signed_change(self):
        rows = [dict(epoch=i, model="l", a=np.exp(t), j=[3., 2., t*t-2*t],
                     dj_dln_a_gravity={"total":[0., 0., 2*t-2], "gas":[0., 0., 1.-t],
                                        "uniform":[0., 0., 0.]})
                for i, t in enumerate((-.8, -.5, -.3, -.1))]
        for selection in (rows[:2], rows):
            result = budget(selection)["fields"]
            close(result["total"]["projected_fraction"], 1.)
            close(result["total"]["relative_vector_residual"], 0., atol=1.e-13)
            close(result["gas"]["projected_fraction"], -.5)
            self.assertIsNone(result["uniform"]["direction_cosine"])
        close(result["total"]["quadrature_difference_over_change"], 0., atol=1.e-13)
        for invalid in (rows[::-1], rows[:1]*2, rows[:1], [rows[0], dict(rows[1], model="q")]):
            with self.assertRaises(ValueError):
                budget(invalid)


if __name__ == "__main__":
    unittest.main()
