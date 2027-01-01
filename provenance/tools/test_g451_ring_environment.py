"""Check the periodic cutout mask and the controlled QUMOND field change."""
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from g451_ring_environment import exterior_contrast, exterior_vectors, load_parent
from rar_zoom_source import point_forces


class RingEnvironmentTests(unittest.TestCase):
    def test_baryon_cosmology_with_rounded_initial_matter_density(self):
        state = dict(step=621, active_stars=0, aexp=.02)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "snapshot.h5"
            with h5py.File(path, "w") as handle:
                handle.create_group("header").attrs.update(
                    omega_m=float(np.float32(.0493017)), omega_b=.0493017, aexp=state["aexp"],
                    boxlen_ini=25., h0=67.5, boxlen=1., nboundary=0, levelmin=1, nlevelmax=1,
                    qumond_force_enabled=1, nstep_coarse=621, qumond_source_generation=621,
                )
                handle["particles/mass"] = np.empty(0)
                handle.create_group("sinks").attrs["nsink"] = 0
                handle["hydro/level_1/uold_1"] = np.ones(8)
                amr = handle.create_group("amr/level_1")
                amr["son_flag"] = np.zeros(8, dtype=int)
                for i in range(1, 4):
                    amr[f"xg_{i}"] = [.5]
            mass, level, _ = load_parent(path, state)
            self.assertEqual(level, 1)
            self.assertTrue(np.all(mass > 0))
            with h5py.File(path, "r+") as handle:
                handle["header"].attrs["omega_m"] = .3
            with self.assertRaisesRegex(ValueError, "gas only"):
                load_parent(path, state)

    def test_complement_wraps_and_uses_parent_mean(self):
        n = 16
        mass = np.full((n, n, n), 7.)
        mass[15, 15, 3] += 3.
        mass[8, 8, 8] += 5.
        exterior, inside_mass = exterior_contrast(mass, (-2, 14, 2), 4)
        self.assertEqual(inside_mass, 7.*4**3+3.)
        self.assertEqual(exterior[15, 15, 3], 0.)
        self.assertEqual(exterior[1, 0, 5], 0.)
        self.assertAlmostEqual(exterior[8, 8, 8], 5.-8./n**3)
        uniform, _ = exterior_contrast(np.ones_like(mass), (-2, 14, 2), 4)
        points = np.array([[0., .23, .13], [1., .23, .13]])
        np.testing.assert_array_equal(exterior_vectors(uniform, 32., points), np.zeros((2, 3)))
        field = exterior_vectors(exterior, 32., points)
        np.testing.assert_array_equal(field[0], field[1])
        self.assertGreater(np.linalg.norm(field[0]), 0.)

    def test_external_acceleration_modifies_only_qumond(self):
        baryons = np.zeros((16, 16, 16))
        baryons[7:10, 7:9, 8] = 1.e7
        centre = np.array([7.5, 7.5, 7.5])
        meta = dict(cell_kpc=1., center_grid=centre)
        radial = np.array([[1., 0., 0.], [0., -1., 0.], [-1., 0., 0.]])
        at = centre + 3*radial
        baseline = point_forces(baryons, None, meta, at, radial)
        zero = point_forces(baryons, None, meta, at, radial, external_newtonian_m_s2=np.zeros(3))
        applied = point_forces(baryons, None, meta, at, radial,
                               external_newtonian_m_s2=np.array([1., -2., 1.5])*1.e-10)
        np.testing.assert_array_equal(zero["qumond"], baseline["qumond"])
        np.testing.assert_array_equal(applied["baryon"], baseline["baryon"])
        self.assertGreater(np.max(np.abs(applied["qumond"]-baseline["qumond"])), 1.e-13)


if __name__ == "__main__":
    unittest.main()
