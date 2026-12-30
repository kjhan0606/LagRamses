"""Analytical and coverage tests for the G451 comoving gas measurement."""
import unittest
import numpy as np

from g451_aperture_history import Sites, kernel, moments, flow


class Check(unittest.TestCase):
    def test_uniform_and_converging(self):
        for centred in (False, True):
            offsets, w, grad = kernel(13.23, centred)
            r = offsets + (0 if centred else .5)
            np.testing.assert_allclose(w.sum(), 1., atol=1.e-14)
            data = np.ones((2, len(w), 4))
            data[0, :, 1:] = [1., 2., -5.]
            # v = -H r. A uniform field gives d density/d ln a = +3.
            data[1, :, 1:] = -1.6*r
            out = moments(data, w, grad, 1.6)
            np.testing.assert_allclose(out[:, :2], 1., rtol=1.e-12)
            np.testing.assert_allclose(out[:, 2:], [[0., 0.], [3., 0.]], atol=.001)

    def test_translation_of_gradient(self):
        delta, w, grad = kernel(13.23, True)
        d = 1.+delta[:, 1]*.02
        data = np.column_stack((d, 0*d, 2*d, 0*d))[None]
        result = moments(data, w, grad, 2.)[0]
        np.testing.assert_allclose(result[2], -.02, atol=1.e-5)
        np.testing.assert_allclose(result[2], result[3], atol=1.e-12)

    def test_missing_and_periodic(self):
        sites = Sites(np.array([[0, 0, 0]]), np.array([[0,0,0],[60,60,60]]), 3.5)
        arr = np.ones((*sites.shape, 4))
        np.testing.assert_allclose(sites.sample(arr, 2.)[:, 0], 1.)
        b, c = sites.index(np.array([[4095,0,0]]))
        arr[b, c] = np.nan
        inside = np.isfinite(sites.sample(arr, 2.)[:, 0])
        np.testing.assert_array_equal(inside, [True, False, True, False, True])

    def test_trapezoids(self):
        meta = [dict(aexp=a, source_present=False) for a in [.01,.011,.014,.02]]
        x = np.log([m['aexp'] for m in meta])
        arr = np.column_stack((x*0, x**2, 2*x, x))
        d, predicted, bulk = flow(meta, arr)
        np.testing.assert_allclose([predicted, 2*bulk], d)
        meta[-1]['source_present'] = True
        self.assertIsNone(flow(meta, arr))


if __name__ == '__main__':
    unittest.main(verbosity=2)
