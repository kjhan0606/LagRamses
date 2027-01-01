"""Check the periodic ring sampler and the linear and nonlinear split."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_parent_ring_forces import compare, project, ring_table, sample_source_partition, solve_samples
from g451_ring_environment import AZIMUTHS, RADII, compare as cutout_comparison, exterior_contrast, load_parent
from rar_zoom_ring_forces import measure
from peak_uniform_force import periodic_acceleration
from test_g451_ring_environment import gas_snapshot


class ParentRingTests(unittest.TestCase):
    def test_project_across_periodic_boundary(self):
        x = np.cos(2*np.pi*(np.arange(8)+.5)/8)
        field = np.zeros((3, 8, 8, 8))
        field[0] = x[:, None, None]
        positions = np.array([[.0625, .5, .5], [.9375, .5, .5], [.1875, .5, .5]])
        radial = np.array([[[-1., 0., 0.], [1., 0., 0.]]])
        result = project(field, positions, radial)
        np.testing.assert_allclose(result, [[x[-1]-x[0], x[0]-x[1]]], rtol=1.e-14)

    def test_source_partition_wraps_and_keeps_the_periodic_zero_mode_convention(self):
        positions = np.array([[.95, .32, .32], [.84, .32, .32], [.08, .32, .32]])
        radial = np.array([[[-1., 0., 0.], [1., 0., 0.]]])
        geometry = positions, radial
        inside = np.zeros((16,)*3)
        outside = np.zeros_like(inside)
        inside[0, 5, 5] = 4.e-12
        outside[6, 5, 5] = -2.e-12
        parts, accuracy = sample_source_partition(inside+outside, (-2, 3, 3), 6, geometry)
        for label, source in (("inside", inside), ("outside", outside)):
            acceleration, _ = periodic_acceleration(source)
            np.testing.assert_allclose(parts[label], project(acceleration, *geometry), rtol=1.e-13, atol=1.e-26)
            self.assertLess(accuracy[label], 1.e-9)
        only_inside, accuracy = sample_source_partition(inside, (-2, 3, 3), 6, geometry)
        np.testing.assert_array_equal(only_inside["outside"], 0.)
        self.assertEqual(accuracy["outside"], 0.)

    def test_parent_split_stays_linear_only_for_newtonian_gravity(self):
        n = 16
        angle = 2*np.pi*(np.arange(n)+.5)/n
        density = 1.e8*(2+np.cos(angle[:, None, None])+.2*np.sin(angle[None, :, None]))
        mass = np.broadcast_to(density, (n,)*3)
        exterior, _ = exterior_contrast(mass, (-2, 5, 5), 6)
        total = mass-mass.mean()
        positions = np.array([[.91, .43, .42], [.79, .43, .42], [.03, .43, .42]])
        radial = np.array([[[-1., 0., 0.], [1., 0., 0.]]])
        geometry = {"test": (positions, radial)}
        full, _ = solve_samples(total, 4.e-22, geometry)
        inside, _ = solve_samples(total-exterior, 4.e-22, geometry)
        outside, _ = solve_samples(exterior, 4.e-22, geometry)
        uniform, _ = solve_samples(total-exterior, 4.e-22, geometry,
                                   external=outside["test"]["newtonian_vectors"][0])
        native = [dict(radius_physical_kpc=8., inward_force_median_m_s2=0.,
                       cell_width_physical_min_median_max_kpc=[1., 2., 3.],
                       azimuths_in_center_leaf=0, distinct_leaf_cells=2)]
        rows, error = ring_table(full["test"], inside["test"], outside["test"], native, 4., {},
                                 uniform=uniform["test"])
        self.assertLess(error, 1.e-23)
        report = json.loads(json.dumps(rows, allow_nan=False))[0]
        self.assertTrue(report["parent_resolved"])
        self.assertGreater(report["nonadditive_rms_m_s2"], 1.e-14)
        delta = uniform["test"]["qumond"] - inside["test"]["qumond"]
        self.assertGreater(report["uniform_response_rms_m_s2"], 1.e-15)
        np.testing.assert_allclose(report["uniform_response_rms_m_s2"], np.sqrt(np.mean(delta**2)))
        remainder = full["test"]["qumond"] - uniform["test"]["qumond"] - outside["test"]["qumond"]
        np.testing.assert_allclose(report["nonadditive_minus_uniform_rms_m_s2"],
                                   np.sqrt(np.mean(remainder**2)), rtol=1.e-12, atol=1.e-25)
        zero, _ = solve_samples(total-exterior, 4.e-22, geometry, external=np.zeros(3))
        np.testing.assert_array_equal(zero["test"]["qumond"], inside["test"]["qumond"])


    def test_matched_cutout_replays_on_two_parent_meshes(self):
        state = dict(step=621, active_stars=0, aexp=.02)
        frames = {}
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "snapshot.h5"
            gas_snapshot(path, state)
            with h5py.File(path, "r+") as handle:
                gas = handle["hydro/level_4/uold_1"]
                gas[:] = 1+.1*np.cos(.12*np.arange(gas.size))
            mass, level, box = load_parent(path, state)
            for name, centre in (("tag", [.49, .5, .5]), ("full", [.63, .45, .48])):
                normal = [.1, .2, 1.]
                native = measure(path, RADII, [0.], centre, normal, AZIMUTHS)["rings"]
                rings = [dict(r_kpc=row["radius_physical_kpc"], inward_m_s2=row["inward_force_median_m_s2"],
                              centre_hits=row["azimuths_in_center_leaf"], distinct_cells=row["distinct_leaf_cells"],
                              max_cell_kpc=row["cell_width_physical_min_median_max_kpc"][-1]) for row in native]
                frames[name] = dict(xyz_box=centre, j_kpc_kms=normal, rings=rings)
            with patch("g451_ring_environment.LAYOUTS", (("base", 0, 8),)):
                prior = dict(parent_level=level, parent_gas_mass_msun=float(mass.sum()), parent_box_proper_kpc=box,
                             sites={key: cutout_comparison(path, mass, level, box, frame)
                                    for key, frame in frames.items()})
            for refinement in (0, 1):
                result = compare(path, state, prior, frames, refinement, include_uniform=True, split_phantom=True)
                report = json.loads(json.dumps(result, allow_nan=False))
                self.assertEqual(report["cells"], 2**(level+refinement))
                for data in report["sites"].values():
                    self.assertIsNotNone(data["rings"][3]["cutout_uniform_external_qumond_m_s2"])
                    self.assertIsNone(data["rings"][-1]["cutout_uniform_external_qumond_m_s2"])
                    self.assertLess(data["newtonian_linearity_max_m_s2"], 1.e-23)
                    self.assertEqual(len(data["exterior_newtonian_centre_m_s2"]), 3)
                    self.assertIn("nonadditive_minus_uniform_relative_rms", data["rings"][3])
                    self.assertLess(data["uniform_remainder_source_closure_m_s2"], 1.e-22)
                    self.assertEqual(data["rings"][3]["uniform_remainder_source_rms_m_s2"].keys(),
                                     {"inside", "outside"})


if __name__ == "__main__":
    unittest.main()
