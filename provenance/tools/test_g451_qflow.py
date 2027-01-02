"""Synthetic calculations only. The two snapshots are read by the Slurm job."""
import unittest
import numpy as np
import g451_qflow as q


class TestFlow(unittest.TestCase):
    def test_periodic_moments(self):
        rng = np.random.default_rng(60)
        fields = rng.normal(size=(7, 10, 11, 13))
        fields[0] = np.exp(fields[0])
        for r, n in ((2, 33), (4, 257)):
            offsets = q.sphere(r)
            self.assertEqual(len(offsets), n)
            result = q.maps(fields, .42, 1.9, offsets)
            for index in np.ndindex(fields.shape[1:]):
                compare = q.direct(fields, index, .42, 1.9, offsets)
                np.testing.assert_allclose([x[index] for x in result], compare, atol=2e-12, rtol=0)

    def test_translation_rotation_and_homogeneous_limit(self):
        scale, H = 3.1, .35
        xyz = np.indices((13,)*3).reshape(3, -1).T
        r = (xyz-6)*scale
        v = np.cross(r, [1., 2., -3.])+[5., -8., 4.]
        mass = 1.0+(xyz[:, 0] % 3)
        for speed, force in [(0., 0.), (.9, -.25), (-.25, 2.), (-1.5, .07)]:
            velocity = v + speed*H*r
            gravity = [2., 3., -4.]-force*H**2*r
            data = np.column_stack((mass, velocity, gravity)).T.reshape(7, 13, 13, 13)
            for radius in q.RADII:
                result = q.maps(data, scale, H, q.sphere(radius))
                np.testing.assert_allclose([x[6,6,6] for x in result[1:]], [1+speed, force], atol=1e-13, rtol=0)

    def test_joint_signs_and_boundaries(self):
        inside = np.array([True, False, False, False, True, False])
        d = np.array([-.5, .5, -.2, 1., 2., 0.])
        c = np.array([1., 2., -1., 0., -.2, 2.])
        table, flag = q.counts((None,d,c), (None,d+.1,c), inside)
        self.assertEqual(table["inside"]["contracting_inward"], 1)
        self.assertEqual(table["inside"]["faster_outward"], 1)
        self.assertEqual(table["outside"]["contracting_inward"], 0)
        self.assertEqual(table["outside"]["contracting"], 1)
        self.assertEqual(q.transitions(flag["slower_inward"], flag["contracting"]),
                         dict(both_times=1, only_z39=2, only_z29=1, neither=2))

    def test_invalid_units(self):
        with self.assertRaises(ValueError):
            q.maps(np.ones((7, 11, 11, 11)), 1., 0., q.sphere(2))


if __name__ == "__main__":
    unittest.main()
