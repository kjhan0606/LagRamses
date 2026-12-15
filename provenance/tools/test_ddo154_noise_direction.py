import unittest

import numpy as np

from ddo154_noise_direction import project, uncertainty


class Direction(unittest.TestCase):
    def setUp(self):
        self.gap = np.linspace(-.1, .2, 7)**2
        self.basis = np.diff(np.eye(7), axis=0)
        self.cov = np.eye(7) + .2
        self.v = np.arange(40., 47.)
        self.pair = np.array([self.v, 1.4*self.v*10**(.5*self.gap)])

    def measure(self, pair):
        return project(pair, self.gap, self.cov, self.basis)

    def test_scale_and_sign(self):
        for k, pair in [(1, self.pair), (-1, self.pair[::-1]), (0, [self.v, 2*self.v])]:
            result, _ = self.measure(pair)
            self.assertAlmostEqual(result["signed_fraction"], k)
            self.assertAlmostEqual(result["perpendicular_distance"], 0)

    def test_gradient(self):
        _, grad = self.measure(self.pair)
        for j, e in enumerate(np.eye(14).reshape(14, 2, 7)):
            def value(t):
                return self.measure(self.pair+t*e)[0]["signed_fraction"]
            self.assertAlmostEqual((value(.0001)-value(-.0001))/.0002, grad[j], places=8)

    def test_shared(self):
        _, grad = self.measure([self.v, self.v])
        c = np.tile(np.eye(7), (2, 2))
        result = uncertainty(grad, c)
        self.assertAlmostEqual(result["paired_sd"], 0)
        self.assertGreater(result["independent_sd"], 0)
        self.assertAlmostEqual(uncertainty(grad, np.eye(14))["paired_sd"], result["independent_sd"])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            project(self.pair, np.ones(7), self.cov, self.basis)
        with self.assertRaises(ValueError):
            uncertainty(np.ones(14), np.eye(14)-.1)
        with self.assertRaises(ValueError):
            self.measure(-self.pair)
