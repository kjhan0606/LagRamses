import unittest
from types import SimpleNamespace
from unittest.mock import Mock

import h5py
import numpy as np

from g451_q29_kinematics import SITES, RADII, UnresolvedSpin, census, compare_sites, motion, reference


def rings(c, m=None):
    return dict(xyz_box=list(c), rings=[
        dict(r_kpc=r, max_cell_kpc=.22, vphi_kms=5., vr_kms=0.,
             vr_rms_kms=1., sigma_phi_kms=1., centre_hits=0) for r in RADII])


class EarlyMeasurement(unittest.TestCase):
    def setUp(self):
        self.p = (.98, .5, .5)
        self.q = (.02, .5, .5)
        self.state = dict(box_kpc=100., peaks={s: dict(xyz_box=self.q) for s in SITES})
        self.old = {s: motion(rings(self.p), 3.) for s in SITES}

    def test_proper_speed_and_resolution(self):
        item = motion(rings(self.p), 2.)["proper"]
        self.assertEqual(item["intervals"][0]["sampled_radii_proper_kpc"], [.5, 1., 2.])
        self.assertIn("radial_resolution", item["samples"][0]["flags"])
        self.assertEqual(item["samples"][-1]["vr_mean_proper_kms"], 16.)

    def test_fixed_centre_and_reselection(self):
        measure = Mock(side_effect=rings)
        sites = compare_sites(self.old, self.state, {self.q: 0, self.p: 1}, measure, 1.)
        self.assertEqual(measure.call_count, 2)
        for item in sites.values():
            self.assertAlmostEqual(item["separation_at_z29_proper_kpc"], 4.)
            self.assertEqual(item["previous_position"]["profile"]["xyz_box"], list(self.p))
            self.assertEqual(item["new_peak"]["profile"]["xyz_box"], list(self.q))

    def test_unresolved_does_not_invalidate_other_frame(self):
        def trial(c, m):
            if c == self.p:
                raise UnresolvedSpin("no spin")
            return rings(c)
        sites = compare_sites(self.old, self.state, {self.q: 0, self.p: SimpleNamespace(count=1)}, trial, 1.)
        self.assertEqual(sites["tag"]["previous_position"]["status"], "unresolved_spin")
        self.assertEqual(sites["tag"]["new_peak"]["status"], "measured")

    def test_reference_wrong_position(self):
        state = dict(self.state, step=779, aexp=.025)
        refs = dict(selections={s:"tag" for s in SITES}, profiles=dict(tag=rings(self.p)))
        with self.assertRaisesRegex(ValueError, "wrong reference peak"):
            reference(dict(stage="z39", scope="pair", models=dict(q=state)),
                      dict(centre_rings=dict(q=refs), spheres=dict(q=dict(H_kms_per_kpc=1.))))

    def test_missing_ring_and_invalid_expansion(self):
        p = rings(self.q)
        with self.assertRaises(ValueError):
            motion(p, 0.)
        p["rings"].pop()
        with self.assertRaises(ValueError):
            motion(p, 1.)

    def test_independent_snapshot_reader(self):
        from concurrent.futures import ProcessPoolExecutor
        import multiprocessing
        import os
        from g451_birth_conditions import test

        with ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context("spawn")) as pool:
            pending = pool.submit(test)
            actual = motion(rings(self.q), 1.)
            self.assertNotEqual(pool.submit(os.getpid).result(), os.getpid())
            self.assertIsNone(pending.result())
            self.assertEqual(actual["proper"]["outermost_interval_sample_proper_kpc"], 4.)

    def test_census_with_a_star_and_sink(self):
        with h5py.File("synthetic.h5", "w", driver="core", backing_store=False) as f:
            f.create_group("header").attrs.update(qumond_force_enabled=1, qumond_source_generation=900)
            p = f.create_group("particles")
            p.attrs.update(npart_total=2, nstar_tot=2)
            p["identity"], p["ptypep"], p["birth_epoch"] = [2, 3], [1, 2], [.01, 0.]
            p["mass"], p["mp0"] = [1., 1.], [1.5, 1.]
            f.create_group("sinks").attrs["nsink"] = 1
            state = dict(particles=2, step=900, active_stars=1, sinks=1, cumulative_births=2,
                         nonzero_particle_epochs=1, active_stellar_mass_code=1.,
                         active_initial_stellar_mass_code=1.5)
            self.assertEqual(census(f, state)["active_stars"], 1)
            with self.assertRaisesRegex(ValueError, "inventory mismatch"):
                census(f, dict(state, active_stars=0))
            with self.assertRaisesRegex(ValueError, "wrong QUMOND field"):
                census(f, dict(state, step=901))


if __name__ == "__main__":
    unittest.main()
