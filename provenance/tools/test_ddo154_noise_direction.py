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


class Margin(unittest.TestCase):
    def setUp(self):
        self.n = np.arange(40., 47.)**2
        self.q = self.n * 10**(np.linspace(-.04, .05, 7) + .005*np.arange(7.)**2)
        self.p = np.arange(7.)**2
        self.v = np.sqrt(np.array([self.n, self.q]) - self.p)
        self.c = np.eye(7) + .3
        self.b = np.diff(np.eye(7), axis=0)

    def evaluate(self, v):
        from ddo154_noise_direction import margins
        return margins(v, self.p, self.q, self.n, self.c, self.b)

    def test_order_and_direct_distances(self):
        result, _ = self.evaluate(self.v)
        self.assertTrue(result["opposite_order"])
        self.assertLess(result["natural"], 0)
        self.assertAlmostEqual(result["natural"], -result["robust"])
        for speed, key in zip(self.v*1.1, ("natural", "robust")):
            def distance(model):
                d = self.b @ np.log10((speed**2+self.p)/model)
                return d @ np.linalg.solve(self.b @ self.c @ self.b.T, d)
            self.assertAlmostEqual(self.evaluate(self.v*1.1)[0][key], distance(self.n)-distance(self.q))

    def test_corrected_derivative(self):
        _, derivative = self.evaluate(self.v)
        for e in np.eye(14).reshape(14, 2, 7):
            def shift(t):
                return self.evaluate(self.v+t*e)[0]["robust_minus_natural"]
            self.assertAlmostEqual((shift(.0001)-shift(-.0001))/.0002,
                                   np.sum(e*derivative*[[-1], [1]]), places=9)

    def test_paired_margin_noise(self):
        from ddo154_noise_direction import pressure_test
        row = dict(block_channels=1, covariance_kms2=np.tile(np.eye(7), (2, 2)))
        window = dict(rotation_kms=[self.v[0]]*2, sidebands={"high": [row]})
        result = pressure_test(window, self.p, self.q, self.n, self.c, self.b)
        noise = result["noise"]["high"][0]
        self.assertFalse(result["opposite_order"])
        self.assertGreater(noise["natural_sd"], 0)
        self.assertAlmostEqual(noise["difference"]["paired_sd"], 0)
        self.assertGreater(noise["difference"]["independent_sd"], 0)

    def test_ring_alignment_and_archived_scores(self):
        import json
        from unittest.mock import patch
        from ddo154_noise_direction import run
        key = (.65, 64, 512)
        anchors = ("sparc_m_l_0p5", "zhang_photometry")
        bends = np.diff(np.eye(7), n=2, axis=0)[[0, 4]]
        def pad(x):
            return np.pad(x, (2, 3), constant_values=100)
        cases = {key: {"qumond": pad(self.q), **{k: pad(self.n) for k in anchors}}}
        # Archive distances computed independently by direct quadratic forms.
        scores = {}
        for mode, basis in (("free_scale", self.b), ("bends", bends)):
            r = basis @ np.log10(self.n/self.q)
            scores[mode] = dict(qumond=float(np.sqrt(r @ np.linalg.solve(basis @ self.c @ basis.T, r))),
                                nominal_nfw=0.)
        setting = dict(height_kpc=key[0], box_kpc=key[1], mesh=key[2],
                       scores={"circular": {k: {"diagonal": scores} for k in anchors}})
        obs = dict(speed_kms=np.sqrt(self.n).tolist(), cov_dex2={"diagonal": self.c.tolist()})
        archive = dict(settings=[setting], observations={"circular": obs})
        row = dict(block_channels=1, covariance_kms2=np.eye(14).tolist())
        window = dict(rotation_kms=self.v.tolist(), half_width_kms=65, sidebands={"low": [row]})
        rings = dict(order=["natural", "robust"], radii_arcsec=list(range(120, 301, 30)), windows=[window])
        with patch("ddo154_response.library", return_value=(cases, bends, pad(np.sqrt(self.p)))), \
             patch("numpy.loadtxt", return_value=None), patch("pathlib.Path.read_text", return_value=json.dumps(archive)):
            result = run(rings)
        self.assertEqual(len(result), 4)
        json.dumps(result, allow_nan=False)
        for item in result:
            margin = item["fixed_pressure_margin"]
            self.assertTrue(margin["opposite_order"])
            self.assertAlmostEqual(margin["natural"], -item["model_distance"]**2)
            self.assertAlmostEqual(margin["robust"], item["model_distance"]**2)
