"""Small synthetic calibration tests without observational inputs."""
import unittest

import numpy as np

from ddo52_hi_calibration import RADII, SYSTEMIC_KMS, correlated_noise, emission


class CalibrationTest(unittest.TestCase):
    def test_emission(self):
        table = np.ones((12,11))
        table[:,0] = RADII
        table[:,2] = 40
        table[:,8] = 8
        v = SYSTEMIC_KMS + np.arange(45,-46,-1)*2.
        cube, ratio = emission(table,(145,145),(72,72),np.diag([-4.,4.]),
                               [12,7],73,v,np.full_like(v,2.),24)
        self.assertAlmostEqual(ratio,1,places=5)
        for sign in (-1,1):
            spectrum = cube[:,72+sign*18,72-sign*2]
            mean = np.average(v,weights=spectrum)
            sigma = np.sqrt(np.average((v-mean)**2,weights=spectrum))
            self.assertAlmostEqual(sign*(mean-SYSTEMIC_KMS),40*np.sin(np.deg2rad(55.1)),delta=.6)
            self.assertAlmostEqual(sigma,np.hypot(8,.848),delta=.15)

    def test_noise(self):
        template = np.random.default_rng(1).normal(size=(24,48,48))
        stats = dict(channels_zero_based=[0,1,2,3,20,21,22,23],
                     median_channel_rms_jy_beam=.001,
                     spectral_noise_correlations={str(i):dict(median=r)
                                                  for i,r in enumerate([.12,-.05,-.06],1)})
        noise = correlated_noise(template,stats,13)
        np.testing.assert_array_equal(noise,correlated_noise(template,stats,13))
        self.assertAlmostEqual(noise.std(),.001,delta=.00001)
        for lag,expected in enumerate([.12,-.05,-.06,0],1):
            actual = np.corrcoef(noise[:-lag].ravel(),noise[lag:].ravel())[0,1]
            self.assertAlmostEqual(actual,expected,delta=.025)

    def test_fits_round_trip(self):
        import io
        import json
        from pathlib import Path
        import tempfile
        from zipfile import ZipFile
        from astropy.io import fits
        from astropy.wcs import WCS
        from ddo52_hi_calibration import generate, MEMBER, CUBE_FILENAME, PARAM_FILENAME, line_free_noise

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            w = WCS(naxis=3)
            w.wcs.ctype = ['RA---SIN','DEC--SIN','VOPT']
            w.wcs.crpix = [65,65,65]
            w.wcs.crval = [120,41,396200]
            w.wcs.cdelt = [-5/3600,5/3600,-2000]
            velocity = w.spectral.pixel_to_world(np.arange(129)).to_value('km/s')
            template = np.random.default_rng(2).normal(0,.0005,(129,129,129)).astype('f4')
            fits.writeto(root/CUBE_FILENAME,template,w.to_header(),checksum=True)
            meta = dict(shape=list(template.shape),centre_zero_based=[64,64],beam_arcsec=[12,7],
                        beam_pa_deg=73,channel_velocity_km_s=velocity.tolist(),
                        off_line_noise=line_free_noise(template,velocity))
            (root/'cube_input.json').write_text(json.dumps(meta))
            (root/PARAM_FILENAME).write_text('FITSFILE a\nOUTFOLDER b\nINC 55.1\nPA 6.5\nTWOSTAGE false\n')
            table = np.ones((12,11))
            table[:,0],table[:,2],table[:,8] = RADII,40,8
            stream = io.StringIO()
            np.savetxt(stream,table)
            with ZipFile(root/'mock.zip','w') as z:
                z.writestr(MEMBER,stream.getvalue())
            out = root/'mock'
            generate(root,out,root/'mock.zip',3,24)
            with fits.open(out/CUBE_FILENAME) as hdus:
                self.assertEqual(hdus[0].verify_checksum(),1)
                self.assertEqual(hdus[0].header['OBJECT'],'DDO52_MOCK')
                self.assertEqual(hdus[0].shape,template.shape)
            self.assertIn(str(out/CUBE_FILENAME),(out/PARAM_FILENAME).read_text())
            from ddo52_mask_pair import mask_response
            other = root/"relaxed"
            other.mkdir()
            (other/CUBE_FILENAME).symlink_to(out/CUBE_FILENAME)
            for path,flag in ((out,0),(other,1)):
                (path/"fit").mkdir()
                fits.writeto(path/"fit/mask.fits",np.full(template.shape,flag,dtype="i2"),w.to_header())
            rows = mask_response(out,other,root/"mock.zip")
            self.assertEqual(len(rows),48)
            for masked,full in zip(rows[:24],rows[24:],strict=True):
                self.assertEqual(masked["full"],full["full"])
                self.assertIsNone(masked["kept"])
                self.assertEqual(full["combined"]["signal_fraction"],1.)
                self.assertEqual(full["shift"],dict(centroid_kms=0.,width_kms=0.))
            meta = json.loads((out/"cube_input.json").read_text())
            meta["calibration"]["outer_scale_arcsec"] = 48
            (out/"cube_input.json").write_text(json.dumps(meta))
            with self.assertRaisesRegex(ValueError,"differs from injection"):
                mask_response(out,other,root/"mock.zip")
