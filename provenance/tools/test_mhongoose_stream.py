import unittest

import numpy as np

from mhongoose_stream import basis, loss, SCALES
from ngc1744_lopsided import basis as original


class Streaming(unittest.TestCase):
    def test_projection(self):
        pts = np.array([[0., 0.], [32., 0.], [0., 32.], [-50., 18.]])
        np.testing.assert_allclose(basis(pts, 62.).reshape(len(pts), 3, 4), original(pts))
        np.testing.assert_allclose(basis(pts, 0.), 0.)
        np.testing.assert_allclose(basis(pts, 90.).sum(axis=1)[1:3],
                                   [[[.5, 0.], [0., 0.]], [[0., 0.], [0., .5]]])

    def test_extremum(self):
        v = np.random.default_rng(444).normal(size=(len(SCALES), 2, 2))
        for coherent in (True, False):
            q = v.sum(axis=0) if coherent else v
            phase = q / np.linalg.norm(q, axis=-1, keepdims=True)
            self.assertAlmostEqual(loss(v, coherent), float((phase*v).sum()))
        self.assertLessEqual(loss(v, True), loss(v, False))

    def test_opposite_phases(self):
        v = np.zeros((3, 2, 2))
        v[:2, 0, 0] = (1., -1.)
        self.assertEqual(loss(v, True), 0.)
        self.assertEqual(loss(v, False), 2.)


if __name__ == "__main__":
    unittest.main()
