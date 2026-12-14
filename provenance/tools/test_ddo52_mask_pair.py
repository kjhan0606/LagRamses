"""Small synthetic paired recovery tests."""
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from astropy.io import fits

from ddo52_mask_pair import alternative, compare, RADII


class PairTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)/'products'
        self.other = Path(tmp.name)/'relaxed'
        self.base.mkdir()
        (self.base/'natural_crop.fits').touch()
        (self.base/'natural.par').write_text(
            f'FITSFILE {self.base}/natural_crop.fits\nOUTFOLDER {self.base}/fit\n'
            'MASK SMOOTH\nBLANKCUT 2.5\nTWOSTAGE false\nFACTOR 2\n')
        truth = dict(rotation_kms=[40]*12, dispersion_kms=[8]*12, seed=7)
        (self.base/'cube_input.json').write_text(json.dumps(dict(calibration=truth)))
        alternative(self.base, self.other)
        for path, speed in [(self.base,41), (self.other,39)]:
            self.write_table(path,speed)
            (path/'fit').mkdir()
            fits.writeto(path/'fit/mask.fits',np.array([1,int(path==self.other)],dtype='i2'))

    def write_table(self,path,speed,missing=None):
        with (path/'comparison.csv').open('w') as stream:
            out = csv.writer(stream)
            out.writerow(['radius_arcsec','usable_refit','vrot_published_km_s','vrot_refit_km_s',
                          'dispersion_published_km_s','dispersion_refit_km_s'])
            for r in RADII:
                out.writerow([r,r!=missing,40,speed if r==72 else 40,8,7])

    def test_change(self):
        report = compare(self.base,self.other)
        self.assertTrue(report['opposite_signs'])
        self.assertAlmostEqual(report['paired_delta_dex'],2*np.log10(39/41))
        self.assertEqual(report['added_voxels'],1)
        self.assertEqual(report['standard']['dispersion_errors_kms'],[-1]*12)
        self.assertIn('BLANKCUT 2.0',(self.other/'natural.par').read_text())

    def test_failed_rings(self):
        for r in [9,108]:
            self.write_table(self.other,39,missing=r)
            report = compare(self.base,self.other)
            self.assertIsNone(report['opposite_signs'])
            self.assertIsNone(report['paired_delta_dex'])
            self.assertEqual(report['relaxed']['recovered_dex'] is None, r==108)

    def test_unchanged_mask(self):
        fits.writeto(self.other/'fit/mask.fits',np.array([1,0],dtype='i2'),overwrite=True)
        with self.assertRaises(ValueError):
            compare(self.base,self.other)


class SignalResponse(unittest.TestCase):
    def test_asymmetric_mask(self):
        from ddo52_mask_pair import signal_moments
        offset = np.arange(-2.,3.)[:,None]
        width = np.array([2.,1.,1.,1.,2.])
        signal = np.array([1.,2.,4.,2.,1.])[:,None]
        mask = offset<2
        cube = signal + .5
        out = signal_moments(offset,width,signal,cube,mask,1.)
        self.assertAlmostEqual(out["combined"]["signal_fraction"],10/12)
        self.assertAlmostEqual(out["combined"]["mean_selected_noise_jy_beam_kms"],2.5)
        self.assertAlmostEqual(out["red"]["mean_lost_signal_jy_beam_kms"],2.)
        self.assertAlmostEqual(out["shift"]["centroid_kms"],-.4)
        self.assertLess(out["shift"]["width_kms"],0.)
        self.assertEqual(out,signal_moments(offset[::-1],width[::-1],signal[::-1],cube[::-1],mask[::-1],1.))
        empty = signal_moments(offset,width,signal,cube,mask*0,1.)
        self.assertIsNone(empty["shift"])
        with self.assertRaises(ValueError):
            signal_moments(offset,width,signal,cube,mask*2,1.)
