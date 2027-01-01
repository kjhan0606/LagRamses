"""Synthetic G451 particle censuses without simulation data."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_radial_purity import particle_profile


class TestRadialPurity(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "data_00002.h5"

    def fixture(self, model="l", level=13, *, fine_outside=False, spin_axis=None):
        # A 64 kpc proper box. The centre is one kpc from the x face.
        centre = [1 / 64, .5, .5]
        a = 1 / 16
        baryons = .05
        matter = .3 if model == "l" else baryons
        fine = (1 - baryons / matter) / 8**level if model == "l" else None
        # Include a zero-mass star and a cloud. The outer star lies outside
        # the sphere despite lying in a 20.87 kpc half-width cube.
        particles = [(1, .2, 0, 0, 0), (1, 0., 0, 0, 0), (2, .1, 0, 0, 0),
                     (1, .2, 0, 0, 20.86), (1, .2, 15, 15, 0)]
        if model == "l":
            particles.extend([(0, fine * 8, -2, 0, 0), (0, fine * 64, 0, 0, 20.88),
                              (0, fine, 0, 21 if fine_outside else 15, 0)])
        extra_stars = 0
        if spin_axis is not None:
            particles.extend([(1, .2, -.125, 0., 0.), (1, .2, .125, 0., 0.)])
            extra_stars = 2
        with h5py.File(self.path, "w") as f:
            f.create_group("header").attrs.update(dict(
                aexp=a, boxlen_ini=1.024, h0=100., boxlen=1., levelmin=8,
                omega_b=baryons, omega_m=matter, qumond_force_enabled=int(model == "q")))
            p = f.create_group("particles")
            p.attrs["npart_total"] = len(particles)
            rows = np.asarray(particles)
            p["ptypep"] = rows[:, 0].astype(np.int32)
            p["mass"] = rows[:, 1]
            for i in range(3):
                p[f"x_{i+1}"] = (centre[i] + rows[:, i+2] / 64) % 1.
            if extra_stars:
                p["identity"] = np.arange(1, 1 + len(particles))
                velocity = np.zeros((len(particles), 3))
                velocity[-extra_stars:] = np.cross(spin_axis, rows[-extra_stars:, 2:])
                for i in range(3):
                    p[f"v_{i+1}"] = velocity[:, i]
        inside_fine = int(model == "l" and not fine_outside)
        outer = dict(radius_proper_kpc=20.87, positive_mass_stars=2 + extra_stars,
                     dark_matter_particles=inside_fine + int(model == "l"),
                     finest_mass_dark_matter_particles=inside_fine,
                     finest_dark_matter_particle_mass_code=fine)
        group = dict(first_star_id=1, centre_box=centre)
        row = dict(snapshot=str(self.path), group=group, selected=dict(group), stars=3 + extra_stars,
                   cdm_records=3 if model == "l" else 0, particle_aperture=outer)
        return dict(stage=f"l{level}-z15", aexp=a, models={model: row},
                    proper_radii_kpc=[.25, .5, 1., 2., 4., 8., 12., 16., 20.87])

    @patch("g451_radial_purity.BLOCK", 2)
    def test_periodic_enclosed_mass_and_exact_surface(self):
        for level in (12, 13):
            profile = self.fixture(level=level)
            report = particle_profile(self.path, "l", level, profile)
            rows = json.loads(json.dumps(report, allow_nan=False))["apertures"]
            self.assertEqual([r["radius_kpc"] for r in rows], profile["proper_radii_kpc"])
            self.assertEqual([r["fine_cdm_count"] for r in rows], [0]*7 + [1]*2)
            self.assertEqual([r["coarse_cdm_count"] for r in rows], [0]*3 + [1]*6)
            self.assertEqual([r["stellar_count"] for r in rows], [1]*8 + [2])
            self.assertIsNone(rows[2]["coarse_cdm_fraction"])
            self.assertEqual(rows[3]["coarse_cdm_fraction"], 1.)
            self.assertAlmostEqual(rows[-1]["coarse_cdm_fraction"], 8 / 9)

    def test_global_finest_particle_outside_sphere(self):
        profile = self.fixture(fine_outside=True)
        final = particle_profile(self.path, "l", 13, profile)["apertures"][-1]
        self.assertEqual(final["fine_cdm_count"], 0)
        self.assertEqual(final["coarse_cdm_fraction"], 1.)
        with h5py.File(self.path, "r+") as f:
            f["particles/mass"][-1] *= 8
            profile["models"]["l"]["particle_aperture"]["finest_dark_matter_particle_mass_code"] *= 8
        with self.assertRaisesRegex(ValueError, "Missing finest"):
            particle_profile(self.path, "l", 13, profile)

    def test_invalid_mass_class_outside_sphere(self):
        profile = self.fixture()
        with h5py.File(self.path, "r+") as f:
            f["particles/mass"][-2] *= .5
        with self.assertRaisesRegex(ValueError, "hierarchy"):
            particle_profile(self.path, "l", 13, profile)

    def test_qumond_has_no_cdm_anywhere(self):
        profile = self.fixture("q", 12)
        rows = particle_profile(self.path, "q", 12, profile)["apertures"]
        for row in rows:
            self.assertIsNone(row["coarse_cdm_fraction"])
            self.assertEqual(row["coarse_cdm_count"] + row["fine_cdm_count"], 0)
        with h5py.File(self.path, "r+") as f:
            f["particles/ptypep"][-1] = 0
        with self.assertRaisesRegex(ValueError, "Unexpected CDM"):
            particle_profile(self.path, "q", 12, profile)

    def test_all_outer_fields_are_checked(self):
        profile = self.fixture()
        outer = profile["models"]["l"]["particle_aperture"]
        for key, original in list(outer.items()):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "Outer aperture"):
                outer[key] = original + 1
                particle_profile(self.path, "l", 13, profile)
            outer[key] = original

    def test_inconsistent_profile(self):
        profile = self.fixture()
        with self.assertRaisesRegex(ValueError, "level"):
            particle_profile(self.path, "l", 12, profile)
        profile["models"]["l"]["selected"]["centre_box"] = [0., 0., 0.]
        with self.assertRaisesRegex(ValueError, "stellar centre"):
            particle_profile(self.path, "l", 13, profile)


if __name__ == "__main__":
    unittest.main()
