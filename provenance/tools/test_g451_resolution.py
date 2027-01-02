"""Synthetic checks for the G451 resolution measurement."""
from contextlib import chdir
import itertools
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_resolution import (Apertures, all_centres, catalogue, coarsen,
                             density_factor, main, measure_pair, neighbors, overdensity_bracket,
                             sampling_radii, stellar_associations, TARGET)


def fake_model(path, key, pair, ledger, *, association, sample_radii):
    return dict(key=key, path=path, association=association, radii=sample_radii)


class Resolution(unittest.TestCase):
    def test_parallel_model_assignment(self):
        args = (dict(l=Path("left"), q=Path("right")), {}, {}, {"q": {"stars": 7}}, (1., 2., 3.))
        with patch("g451_resolution.measure", fake_model):
            serial = measure_pair(*args, workers=1)
            parallel = measure_pair(*args, workers=2)
        self.assertEqual(serial, parallel)
        self.assertEqual(parallel["q"]["association"]["stars"], 7)
        self.assertIsNone(parallel["l"]["association"])
        with self.assertRaises(ValueError):
            measure_pair(*args, workers=3)

    def test_periodic_blocks_and_exact_cover(self):
        rng = np.random.default_rng(451)
        cells = rng.integers(0, 200, (8, 8, 8), dtype=np.int64)
        direct = sum(np.roll(cells, s, (0, 1, 2))
                     for s in itertools.product((-1, 0, 1), repeat=3))
        np.testing.assert_array_equal(neighbors(cells), direct)
        self.assertEqual(coarsen(cells).sum(), cells.sum())
        # Test exact cell edges and the periodic seam at radius one voxel.
        x = np.arange(64)/64
        for centre in x:
            distance = np.abs(x-centre)
            sel = np.minimum(distance, 1-distance) <= 1/8
            offsets = ((x[sel]*8).astype(int) - int(centre*8)) % 8
            self.assertTrue(set(offsets) <= {0, 1, 7})

    def test_seam_halo_and_diffuse_box(self):
        n = 32
        c = np.zeros((n,)*3, dtype=np.int64)
        # A compact object straddles the three periodic boundaries.
        c[np.ix_([0, n-1], [0, n-1], [0, n-1])] = TARGET//8
        mass = c.astype(float)/TARGET
        result = all_centres(mass, c, 200, 1.)
        self.assertEqual(result['status'], 'requires_halo_measurement')
        self.assertEqual(result['upper_bound'], TARGET)
        self.assertGreaterEqual(result['bands'][1]['max_fine_count'], TARGET)
        c.fill(100)
        mass.fill(n**-3)
        result = all_centres(mass, c, 200, 1.)
        self.assertEqual(result['upper_bound'], 2700)
        self.assertEqual(result['status'], 'excluded_everywhere')
        self.assertEqual(result['bands'][1]['blocks_not_excluded'], 0)

    def test_brute_force_radii(self):
        # Compare with exact enclosed counts for a set of particle spheres.
        rng = np.random.default_rng(100)
        xyz = rng.random((5000, 3))
        xyz[:1200] = (rng.standard_normal((1200, 3))*.016) % 1.
        counts = np.zeros((32,)*3, dtype=np.int64)
        np.add.at(counts, tuple((xyz*32).astype(int).T), 1)
        threshold = density_factor(.025, .315, .685, 0.)
        self.assertAlmostEqual(threshold, 200*(1+.685*.025**3/.315))
        result = all_centres(counts/len(xyz), counts, threshold, 1.)
        samples = 0
        for centre in xyz[:25]:
            delta = xyz-centre
            distances = np.sort(np.linalg.norm(delta-np.rint(delta), axis=1))
            i = np.arange(1, len(xyz)+1)
            passed = i/len(xyz) >= (4*np.pi/3)*threshold*distances**3
            samples += passed.sum()
            self.assertTrue(np.all(i[passed] <= result['upper_bound']))
        self.assertGreater(samples, 100)

    def test_aperture_bounds(self):
        ap = Apertures([0., .5, .5], 1., [.05, .2])
        xyz = np.array([[.99, .5, .5], [.06, .5, .5], [.4, .5, .5]])
        ap.add('gas', xyz, np.array([1., 3., 6.]), .02)
        ap.add('fine_cdm', xyz[:1], np.array([1.]))
        ap.add('coarse_cdm', xyz[1:2], np.array([8.]))
        small, large = ap.rows(10.)
        self.assertEqual([small[k] for k in ('gas_lower_msun', 'gas_msun', 'gas_upper_msun')], [10, 10, 40])
        self.assertEqual(large['mean_cell_msun'], 20)
        self.assertAlmostEqual(large['coarse_cdm_fraction'], 8/9)
        self.assertEqual(small['coarse_cdm_fraction'], 0)

    def test_direct_overdensity_at_a_periodic_centre(self):
        density = 200.
        mass = 4*np.pi/3*density*.12**3
        ap = Apertures([0., .5, .5], 1., [.025, .05, .1, .14, .2, .35])
        ap.add('gas', np.array([[.2, .5, .5]]), np.zeros(1), .01)
        ap.add('fine_cdm', np.array([[.99, .5, .5]]), np.array([.7*mass]))
        ap.add('coarse_cdm', np.array([[.053, .5, .5]]), np.array([.3*mass]))
        result = overdensity_bracket(ap, ap.rows(1.), density, mass, 1.)
        self.assertEqual(result['status'], 'radius_bracketed')
        lower, upper = result['radius_kpc_bounds']
        self.assertEqual(lower, .1)
        self.assertTrue(.12 <= upper < .120001)
        self.assertEqual(result['fine_cdm_count_bounds'], [1, 1])
        self.assertEqual(result['coarse_cdm_count_bounds'], [1, 1])
        np.testing.assert_allclose(result['coarse_cdm_mass_fraction_bounds'], [.3, .3])
        self.assertEqual(result['finest_cdm_status'], 'below_target')

    def test_overdensity_between_samples_is_not_excluded(self):
        density = 200.
        mass = 4*np.pi/3*density*.07**3
        ap = Apertures([.5, .5, .5], 1., [.05, .09, .3])
        ap.add('gas', np.array([[.6, .5, .5]]), np.zeros(1), .01)
        ap.add('fine_cdm', np.array([[.558, .5, .5]]), np.array([mass]))
        result = overdensity_bracket(ap, ap.rows(1.), density, mass, 1.)
        self.assertEqual(result['status'], 'no_confirmed_sample')
        self.assertIsNone(result['radius_kpc_bounds'][0])
        self.assertTrue(.07 <= result['radius_kpc_bounds'][1] < .070001)
        self.assertEqual(result['fine_cdm_count_bounds'], [0, 1])

    def test_bind_to_same_stellar_association_as_rar(self):
        association = dict(first_star_id=8, centre_box=[.99, .1, .2], stars=15)
        other = dict(first_star_id=9, centre_box=[.99, .1, .2], stars=15)
        pair = dict(stage='z29', models={m:dict(aexp=1/30, active_stars=n)
                                        for m,n in [('l',20),('q',0)]})
        rar = dict(stage='z29', aexp=1/30, models=dict(l=dict(selected=association,
                                                            group=association), q={}))
        self.assertEqual(stellar_associations(rar, pair), {'l':association})
        rar['models']['l']['group'] = other
        with self.assertRaises(AssertionError):
            stellar_associations(rar, pair)
        rar['models']['l'] = {}
        self.assertEqual(stellar_associations(rar, pair), {})
        rar['aexp'] = 1/40
        with self.assertRaises(AssertionError):
            stellar_associations(rar, pair)

    def test_late_output_uses_the_epoch_in_its_stage(self):
        with TemporaryDirectory() as folder, chdir(folder):
            Path('snapshots.txt').write_text('z14 l.h5 q.h5\n')
            Path('particles.json').write_text('{}')
            coord = [.2, .3, .4]
            models = {m: dict(peaks=dict(full=dict(xyz_box=coord))) for m in ('l', 'q')}
            pair = dict(stage='z14', z=19, scope='pair', models=models)
            Path('report.json').write_text(json.dumps(pair))
            with patch('g451_resolution.measure', return_value=dict(aexp=1./20, inventory={})):
                with self.assertRaises(AssertionError):
                    main()
            self.assertFalse(Path('resolution.json').exists())
            pair['z'] = 14
            Path('report.json').write_text(json.dumps(pair))
            with patch('g451_resolution.measure', return_value=dict(aexp=1./15, inventory={})):
                main()
            out = json.loads(Path('resolution.json').read_text())
            self.assertEqual((out['stage'], out['z']), ('z14', 14))

    def test_shell_moments_use_requested_edges_across_blocks(self):
        ap = Apertures([0., 0., 0.], 64., [.25, .75, 1., 1.5, 2., 8., 12., 16., 20.87])
        def positions(*r):
            return np.array([[x/64., 0., 0.] for x in r])
        ap.add('gas', positions(63., 1.25, 2., 20.5, 21.), np.array([1., 2., 4., 5., 99.]), .01)
        ap.add('gas', positions(1.75), np.array([3.]), .01)
        ap.add('star', positions(.5, .75, 2., 12.), np.array([1., 0., 3., 1.e-20], dtype='f4'))
        ap.add('sink', positions(1.), np.array([1.e5]))
        profile = ap.rows(2.)
        a, b, c, d = ap.sampled_rows(profile, [1., 2., 16., 20.87], 2.)
        self.assertEqual((a['gas_count'], a['star_count']), (1, 2))
        self.assertEqual(a['star_sampling']['enclosed']['positive_count'], 1)
        self.assertEqual(b['shell_inner_kpc'], 1.)
        self.assertEqual(b['gas_sampling']['shell']['positive_count'], 3)
        self.assertEqual(b['gas_sampling']['shell']['mass_msun'], 18.)
        self.assertAlmostEqual(b['gas_sampling']['shell']['effective_count'], 81./29)
        self.assertAlmostEqual(b['gas_sampling']['enclosed']['effective_count'], 100./30)
        self.assertAlmostEqual(b['star_sampling']['enclosed']['effective_count'], 16./10)
        self.assertEqual(c['star_msun'], b['star_msun'])
        self.assertAlmostEqual(c['star_sampling']['shell']['mass_msun']/2.e-20, 1.)
        self.assertEqual(c['star_sampling']['shell']['effective_count'], 1.)
        self.assertIsNone(c['gas_sampling']['shell']['effective_count'])
        self.assertEqual(d['gas_sampling']['shell']['mass_msun'], 10.)
        self.assertEqual(d['gas_count'], 5)
        self.assertIsNone(d['star_sampling']['shell']['effective_count'])
        self.assertNotIn('gas_sampling', profile[2])
        for invalid in ([], [2., 2.], [2., 1.], [1., 1.8], [1., 22.]):
            with self.assertRaises(ValueError):
                ap.sampled_rows(profile, invalid, 2.)

    def test_empty_star_census_and_cell_crossing_sphere(self):
        ap = Apertures([0., 0., 0.], 64., [1., 2., 3.])
        ap.add('gas', np.array([[1.5/64, 0, 0]]), np.array([2.]), 1./64)
        rows = ap.sampled_rows(ap.rows(3.), [1., 2., 3.], 3.)
        self.assertEqual(rows[0]['gas_upper_msun'], 6.)
        self.assertIsNone(rows[0]['gas_sampling']['enclosed']['effective_count'])
        self.assertEqual(rows[1]['gas_lower_msun'], 0.)
        self.assertEqual(rows[1]['gas_sampling']['shell']['effective_count'], 1.)
        self.assertEqual(rows[-1]['star_sampling']['enclosed'],
                         dict(positive_count=0, mass_msun=0., effective_count=None))
        json.dumps(rows, allow_nan=False)

    def test_sampling_radii_match_the_report(self):
        radii = [.5, 4., 20.87]
        model = dict(selected={}, rings=[dict(radius_kpc=x) for x in radii])
        rar = dict(proper_radii_kpc=radii, models=dict(l=model, q=dict(rings=[])))
        self.assertEqual(sampling_radii(rar), tuple(radii))
        for invalid in ([.5, 4., 20.], [1., 1., 3.], [.5, 4., np.inf], [0., 1., 2.]):
            with self.assertRaises(ValueError):
                sampling_radii(dict(rar, proper_radii_kpc=invalid))
        model.pop('selected')
        with self.assertRaises(ValueError):
            sampling_radii(rar)

    def test_sink_and_stars(self):
        with h5py.File('fixture.h5', 'w', driver='core', backing_store=False) as f:
            p, s = f.create_group('particles'), f.create_group('sinks')
            p.attrs['npart_total'] = 3
            p['identity'] = np.array([1, -1, -1], dtype='<i8')
            p['mass'] = [4., 1., 1.]
            p['ptypep'] = [1, 2, 2]
            s.attrs['nsink'] = 1
            s['idsink'], s['msink'] = [5], [2.]
            for k in (1, 2, 3):
                p[f'x_{k}'] = [.4, .45, .55]
                s[f'xsink_{k}'] = [.5]
            grid = np.zeros((8,)*3)
            info = catalogue(f, {}, grid, None, {})
            self.assertEqual((grid.sum(), info['stars'], info['cloud_samples']), (6., 1, 2))
            p['ptypep'][0] = 0
            with self.assertRaises(AssertionError):
                catalogue(f, {}, grid, None, {})
            p['ptypep'][0] = 1
            p['mass'][2] = 2.
            with self.assertRaises(AssertionError):
                catalogue(f, {}, grid, None, {})


if __name__ == '__main__':
    unittest.main(verbosity=2)
