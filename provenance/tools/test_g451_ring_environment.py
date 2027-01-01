"""Check the periodic cutout mask and the controlled QUMOND field change."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_ring_environment import RADII, AZIMUTHS, compare, exterior_contrast, exterior_vectors, load_parent
from rar_zoom_ring_forces import measure
from rar_zoom_source import point_forces


def gas_snapshot(path, state, *, level=4, box_mpc_h=2.1):
    with h5py.File(path, "w") as handle:
        handle.create_group("header").attrs.update(
            omega_m=float(np.float32(.0493017)), omega_b=.0493017, aexp=state["aexp"],
            boxlen_ini=box_mpc_h, h0=70., boxlen=1., nboundary=0, levelmin=level, nlevelmax=level,
            qumond_force_enabled=1, nstep_coarse=state["step"], qumond_source_generation=state["step"],
        )
        handle["particles/mass"] = np.empty(0)
        handle["particles/ptypep"] = np.empty(0, dtype=int)
        handle.create_group("sinks").attrs["nsink"] = 0
        n = 2**level
        parents = np.indices((n//2,)*3).reshape(3, -1).T
        amr = handle.create_group(f"amr/level_{level}")
        amr["son_flag"] = np.zeros(n**3, dtype=int)
        handle[f"hydro/level_{level}/uold_1"] = np.ones(n**3)
        for axis in range(3):
            amr[f"xg_{axis+1}"] = (2*parents[:, axis]+1)/n
            handle[f"particles/x_{axis+1}"] = np.empty(0)
            handle[f"gravity/level_{level}/f_{axis+1}"] = np.zeros(n**3)


class RingEnvironmentTests(unittest.TestCase):
    def test_baryon_cosmology_with_rounded_initial_matter_density(self):
        state = dict(step=621, active_stars=0, aexp=.02)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "snapshot.h5"
            gas_snapshot(path, state, level=1)
            mass, level, _ = load_parent(path, state)
            self.assertEqual(level, 1)
            self.assertTrue(np.all(mass > 0))
            with h5py.File(path, "r+") as handle:
                handle["header"].attrs["omega_m"] = .3
            with self.assertRaisesRegex(ValueError, "gas only"):
                load_parent(path, state)

    def test_resolved_native_ring_serializes_in_full_comparison(self):
        state = dict(step=621, active_stars=0, aexp=.02)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "snapshot.h5"
            gas_snapshot(path, state)
            mass, level, box = load_parent(path, state)
            centre, normal = [.5, .5, .5], [0., 0., 1.]
            native = measure(path, RADII, [0.], centre, normal, AZIMUTHS)["rings"]
            rings = [dict(r_kpc=row["radius_physical_kpc"], inward_m_s2=row["inward_force_median_m_s2"],
                          centre_hits=row["azimuths_in_center_leaf"], distinct_cells=row["distinct_leaf_cells"],
                          max_cell_kpc=row["cell_width_physical_min_median_max_kpc"][-1]) for row in native]
            frame = dict(xyz_box=centre, j_kpc_kms=normal, rings=rings)
            with patch("g451_ring_environment.LAYOUTS", (("test", 0, 8),)):
                result = compare(path, mass, level, box, frame)
        data = json.loads(json.dumps(result, allow_nan=False))
        self.assertIs(data["layouts"]["test"]["rings"][-1]["native_resolved"], True)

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
