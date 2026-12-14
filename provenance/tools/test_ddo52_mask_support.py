"""Synthetic tests only. No archived sky data are opened."""
import csv
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from ddo52_mask_support import measure, ring_support, RADII


class SupportTest(unittest.TestCase):
    def test_wing(self):
        offset = np.arange(-16, 17, 2)[:,None] * np.ones((1, 3))
        mask = offset >= -8
        flux = np.where(offset < -8, -1., 1.)
        def run(step):
            return list(ring_support(offset[::step], mask[::step], flux[::step], 8, np.full(17, 2)))
        self.assertEqual(run(1), run(-1))
        core, blue, red = run(1)
        self.assertEqual(blue['fraction_sightlines_empty'], 1)
        self.assertEqual(blue['mean_all_jy_beam_kms'], -8)
        self.assertEqual(blue['mean_kept_jy_beam_kms'], 0)
        for row in core, red:
            self.assertEqual(row['fraction_voxels_selected'], 1)

    def test_cube(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'fit').mkdir()
            w = WCS(naxis=3)
            w.wcs.ctype = ['RA---SIN', 'DEC--SIN', 'VOPT']
            w.wcs.crpix = [65,65,41]
            w.wcs.crval = [120,41,396200]
            w.wcs.cdelt = [-2/3600,2/3600,-2000]
            v = w.spectral.pixel_to_world(np.arange(81)).to_value('km/s')
            cube = np.ones((81,129,129), dtype=np.float32)
            mask = np.broadcast_to((v > 396.2)[:,None,None], cube.shape).astype('i2')
            fits.writeto(root/'natural_crop.fits',cube,w.to_header())
            fits.writeto(root/'fit/mask.fits',mask,w.to_header())
            (root/'cube_input.json').write_text(json.dumps(dict(shape=cube.shape,
                centre_zero_based=[64,64],channel_velocity_km_s=v.tolist())))
            with (root/'comparison.csv').open('w') as stream:
                writer = csv.writer(stream)
                writer.writerow(['radius_arcsec','vrot_published_km_s','dispersion_published_km_s'])
                writer.writerows((r,50,8) for r in RADII)
            rows = list(measure(root))
            self.assertEqual(len(rows),72)
            for row in rows:
                self.assertEqual(row['fraction_voxels_selected'], int(row['major_axis_sign']>0))
