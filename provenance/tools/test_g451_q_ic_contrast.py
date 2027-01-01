"""Small analytic fields for the G451 independent Fourier prediction."""
import unittest
import numpy as np

from g451_q_ic_contrast import B, DK, J, RADIUS, compare_cells, detrend, model_cells, predict_modes


class InitialContrast(unittest.TestCase):
    def test_signed_density_and_velocity(self):
        phase = np.zeros((len(J),)*3, complex)
        for sign in (-1, 1):
            for ijk in ((8, 0, 0), (8, 1, 0), (2, -3, 1)):
                phase[tuple(RADIUS + sign*np.array(ijk))] = 1 - 2j*sign
        def transfer(logk):
            return np.column_stack((np.full_like(logk, -3), np.full_like(logk, 2)))
        cube = predict_modes(phase, transfer, 5)
        self.assertTrue(np.all(cube[:, -1, RADIUS+1, RADIUS] == 0))
        self.assertTrue(np.all(cube[:, RADIUS, RADIUS, RADIUS] == 0))
        for mode in ((8, 0, 0), (2, -3, 1)):
            k = DK*np.array(mode)
            amplitude = (1-2j)*np.sqrt(3.02318319258e-11 * DK**3 * np.linalg.norm(k)**.965)
            expected = amplitude*np.r_[-3, 10j*k/(k@k)]
            np.testing.assert_allclose(cube[(slice(None), *tuple(RADIUS+np.array(mode)))], expected, atol=0)

    def test_centres_axes_and_periodicity(self):
        cube = np.zeros((len(J),)*3, complex)
        mode = np.array([2, -1, 3])
        cube[tuple(RADIUS + mode)] = .5j
        cube[tuple(RADIUS - mode)] = -.5j
        parents = np.array([[18, 92, 211], [255, 0, 39]])
        for width in (2, 4, 32):
            z, y, x = (np.indices((width,)*3) + .5)/width - .5
            phase = (parents@mode)[:, None, None, None] + 2*x - y + 3*z
            expected = -np.sin(2*np.pi*phase/B)
            np.testing.assert_allclose(model_cells(cube, parents, width), expected, atol=1.e-14)

    def test_contrast_and_ambiguous_zero(self):
        z, y, x = np.indices((4,)*3)
        plane = np.stack((x - 2*y + 10, 3*z - 1))
        np.testing.assert_allclose(detrend(plane), 0, atol=1.e-14)
        cube = np.zeros((len(J),)*3, complex)
        cube[RADIUS-1, RADIUS, RADIUS] = cube[RADIUS+1, RADIUS, RADIUS] = .5
        xyz = np.array([[3, 6, 9], [5, 7, 11]])
        predicted = model_cells(cube, xyz, 4)
        error = .0001 * (-1.)**(x + y)
        measured = {"full": predicted + plane + 4*error, "cut": predicted + error}
        report = compare_cells(cube, xyz, 4, measured)["parent_plane_removed"]
        self.assertAlmostEqual(report["cut_residual_over_change"], 1/3, places=10)
        measured["cut"] = measured["full"]
        self.assertIsNone(compare_cells(cube, xyz, 4, measured)["raw"]["cut_residual_over_change"])


if __name__ == "__main__":
    unittest.main()
