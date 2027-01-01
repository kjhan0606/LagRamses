"""Exercise the original L12 RAR path with small periodic particle files."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py

import g451_rar_epoch as epoch
from g451_rotation_extent import rotation_candidates
import test_g451_radial_purity as fixtures


class OriginalRings(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.paths = {m: Path(tmp.name)/(m+".h5") for m in "lq"}
        self.models = {}
        for m, path in self.paths.items():
            fixture = fixtures.TestRadialPurity()
            fixture.path = path
            row = fixture.fixture(m, 12)["models"][m]
            # Scale the box and offsets together. Put the first coarse particle
            # 18 proper kpc from the stellar centre across the periodic face.
            with h5py.File(path,"r+") as f:
                f["header"].attrs["boxlen_ini"] = 4.096
                for i, c in enumerate(row["selected"]["centre_box"], 1):
                    field = f[f"particles/x_{i}"]
                    field[:] = (c + ((field[:] - c + .5) % 1. - .5)/4) % 1.
                if m == "l":
                    f["particles/x_1"][5] = (1/64 - 18/256) % 1.
            row.update(status="stellar_frame", radial_velocity_frame="proper",
                       rings=[dict(radius_kpc=r, flags=[], vphi_kms=100., vr_rms_kms=10.,
                                   sigma_phi_kms=5., azimuths_in_center_leaf=0,
                                   largest_cell_proper_kpc=.1, g_bar={}, residuals_dex={})
                              for r in epoch.L13_RADII_KPC])
            self.models[m] = row
        self.report = dict(stage="z15", aexp=1/16, models=self.models,
                           proper_radii_kpc=list(epoch.L13_RADII_KPC))

    def test_rar_stops_inside_first_coarse_particle_but_gas_motion_survives(self):
        # Stub the gas and force solves, keep both particle readers and
        # the native RAR support and gas interval calculations.
        def inventory(path, m, *args):
            return dict(groups=[self.models[m]["group"]], positive_mass_stars=3, zero_mass_stars=0,
                        scale_factor=1/16, h0=100., box_mpc_h=4.096, omega_b=.05, physical_box_kpc=256.)
        def tagged(path, groups, m, box):
            return [dict(self.models[m]["selected"], stellar_mass_msun=1.,
                         g451_gas_aperture=dict(mass_fraction=.8))]
        state = dict(stage="z15", models={m:dict(aexp=1/16,active_stars=3) for m in "lq"})
        with patch.object(epoch, "inventory", inventory), patch.object(epoch, "tagged_associations", tagged), \
             patch.object(epoch, "profile", side_effect=[self.models[m] for m in "lq"]), \
             patch.object(epoch, "inner_profile"), patch.object(epoch, "common_rings", return_value=[]):
            report = epoch.paired_epoch(self.paths, state, radii=epoch.L13_RADII_KPC, original=True)
        self.assertEqual(report["native_streaming_radii_kpc"]["l"], list(epoch.L13_RADII_KPC[:-1]))
        self.assertEqual(report["native_streaming_radii_kpc"]["q"], list(epoch.L13_RADII_KPC))
        self.assertEqual(rotation_candidates(report)["candidate_intervals_proper_kpc"][-1], [12.,16.])
        last = report["models"]["l"]["particle_profile"]["apertures"][-1]
        self.assertEqual(last["coarse_cdm_count"], 1)
        self.assertAlmostEqual(last["coarse_cdm_fraction"], 8/9)
        gas = report["stellar_frame_gas_rotation"]["models"]["l"]["rotation"]
        self.assertEqual(gas["outermost_interval_sample_proper_kpc"], 20.87)
        self.assertEqual(gas["samples"][-1]["rar_flags"], ["enclosed_coarse_cdm"])

    def test_gas_peaks_cannot_replace_stars(self):
        empty = dict(stage="step621", models={m: dict(rings=[]) for m in "lq"})
        epoch.original_apertures({}, empty)
        self.assertNotIn("particle_profile", empty["models"]["l"])
        empty["models"]["l"]["rings"] = [dict(radius_kpc=2.)]
        with self.assertRaisesRegex(ValueError, "stellar centre"):
            epoch.original_apertures({}, empty)

    def test_reject_other_sequence_and_radius_mismatch(self):
        with self.assertRaisesRegex(ValueError, "original"):
            epoch.original_apertures(self.paths, dict(self.report, stage="l13-z15"))
        self.models["l"]["rings"][-1]["radius_kpc"] = 21.
        with self.assertRaisesRegex(ValueError, "radii"):
            epoch.original_apertures(self.paths, self.report)
