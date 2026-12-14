import json
import unittest
import numpy as np
from scipy.sparse import eye

from ngc1744_beam_transfer import apertures
from ngc1744_beam_null import RADII
from ngc1744_sampling import frozen, move, stress
from ngc1744_separation import forecast


class SamplingTest(unittest.TestCase):
    def test_sky_axes(self):
        p = np.eye(2)
        np.testing.assert_allclose(move(p),p)
        cos = np.cos(np.deg2rad(62.))
        np.testing.assert_allclose(move(p,minor=1.)-p,[[0,1/cos]]*2)
        np.testing.assert_allclose(move(p,pa=90),[[0,1/cos],[-cos,0]],atol=1e-15)
        np.testing.assert_allclose(move(p,inc=-62),np.diag([1.,1/cos]))

    def test_translation_cannot_recenter_threshold(self):
        fit = dict(weights=[1.],decision=dict(qumond_above_kms=2.))
        def evaluate(shift):
            return frozen(np.array([[3.+shift]]),np.array([[1.+shift]]),
                          np.zeros((1,1,2,2)),{"beam":np.eye(1)},fit)
        self.assertEqual(evaluate(1.1)["reason"],"threshold_crossed")
        self.assertAlmostEqual(evaluate(.5)["max_pixel_sd_kms_for_5pct_error"],
                               .5*evaluate(0.)["max_pixel_sd_kms_for_5pct_error"])

    def test_signed_flow_and_missing_aperture(self):
        targets = apertures()
        points = targets.reshape(-1,2)
        rows = [dict(morphology="resolved",control="nfw",sigma_kms=0.,radial_kms=v,
                     middle_kpc=mid,smoothed_gap_los_kms=1.,qumond_smoothed_los_kms=1.,
                     control_smoothed_los_kms=0.)
                for v in (-5.,0.,5.) for mid in RADII[2:-2]]
        beam = np.eye(2)
        result = forecast(rows,points,eye(len(points),format="csr"),np.ones(len(points),bool),beam)
        self.assertEqual(result["sigma_and_flow_kms"],[(0.,0.),(0.,-5.),(0.,5.)])
        fields = {("resolved",m):np.zeros((3,len(points))) for m in ("qumond","nfw")}
        stress(result,points,np.ones(len(points)),targets,beam*.01,beam,fields)
        fit = result["results"][0]
        self.assertEqual(len(fit["sampling"]),8)
        self.assertEqual(fit["sampling"]["minor_+1"]["reason"],"missing_aperture")
        self.assertIsNone(fit["sampling_max_pixel_sd_kms_for_5pct_error"])
        stress(result,points,np.ones(len(points)),targets,beam*4,beam,fields)
        self.assertEqual(fit["sampling"]["major_-1"]["reason"],"overlap")
        # Opposite signs of radial curvature must survive a small aperture shift.
        r = np.linalg.norm(points,axis=1)
        curved = -np.log(r)**2
        for model,sign in (("qumond",1.),("nfw",-1.)):
            fields["resolved",model] = np.tile(sign*curved,(3,1))
        fit["weights"] = [0.,0.,0.,0.,1.,0.,0.,0.,0.]
        fit["decision"]["qumond_above_kms"] = 0.
        stress(result,points,np.ones(len(points)),targets,beam*4,beam,fields)
        self.assertGreater(fit["sampling_max_pixel_sd_kms_for_5pct_error"],0.)
        json.dumps(result,allow_nan=False)
