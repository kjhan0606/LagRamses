"""Manufactured velocities only. No archive or beam metadata access."""
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"provenance/tools"))
import ngc1744_zoom_transfer as zoom
from ngc1744_zoom_score import RADII


class FrozenZoom(unittest.TestCase):
    def setUp(self):
        self.targets = zoom.apertures()
        self.points = self.targets.reshape(-1,2)
        self.cold = np.sign(self.targets[...,0])*50.
        self.bump = np.zeros_like(self.cold)
        self.bump[:,2] = 4.
        self.g = np.full_like(self.cold,1.e-10)
        self.fit = dict(rotation=dict(status="conditional"),triplets_kpc=RADII[[[0,2,4],[2,4,6]]].tolist(),
                        triplet_weights=[.1,-.1])
        self.reports = {str(t):dict(tolerance_dex=t,radii_kpc=RADII.tolist(),resolved=self.fit,
                         circular=dict(rotation=dict(status="abstain"))) for t in (.03,.05)}

    def evaluate(self):
        def twice(a):
            return np.tile(a.ravel(),2)
        def sample(path,xy,components,**kw):
            components.update(radial=twice(.5*self.bump),vertical=twice(.25*self.bump),
                              azimuthal_excess=twice(.25*self.bump))
            return dict(gas=twice(self.cold+self.bump),circular=twice(self.cold),
                        vertical_los=components["vertical"]),{}
        def fixed(*args,**kw):
            return dict(halo=twice(self.cold),qumond=twice(self.cold+self.bump)),twice(self.g),{}
        with patch.object(zoom,"sample",sample),patch.object(zoom,"fixed_fields",fixed), \
                patch.object(zoom,"forecast",return_value={"cases":[]}), \
                patch.object(zoom,"ordering_shifts",return_value={}), \
                patch("ngc1744_forward_halo.bracket",return_value={"status":"unsupported"}):
            result = zoom.diagnostic(Path("synthetic"),self.points,np.ones(len(self.points)),
                                     np.eye(2)*1.e-6,cutout=(5,32),frozen_scores=self.reports)
        json.dumps(result,allow_nan=False)
        return result["frozen_scores"]

    def test_shared_ring_reversal(self):
        for report in self.evaluate().values():
            self.assertEqual(report["circular"]["status"],"no_oriented_score")
            for mode in ("direct","beam"):
                row = report["resolved"][mode]
                self.assertTrue(row["closer_model_reverses"])
                self.assertGreater(row["gas_margin_kms"],0)
                self.assertAlmostEqual(row["joint_strict_limit_kms"],row["gas_margin_kms"]/4)
                self.assertAlmostEqual(row["gas_margin_kms"],-row["circular_margin_kms"])
                self.assertAlmostEqual(row["motion_kms"]["vertical"],row["gas_margin_kms"]/4)
                self.assertAlmostEqual(row["motion_kms"]["radial"],row["gas_margin_kms"]/2)

    def test_no_reselection(self):
        self.g[0,6,0] *= 10**.04
        out = self.evaluate()
        self.assertEqual(out["0.03"]["resolved"]["status"],"unmatched_baryons")
        self.assertEqual(out["0.05"]["resolved"]["beam"]["status"],"measured")
        self.g[0,6,0] = 0.
        self.assertEqual(self.evaluate()["0.05"]["resolved"]["status"],"unsupported_baryons")

    def test_orientation_and_invalid_weights(self):
        self.cold *= -1
        self.assertEqual(self.evaluate()["0.03"]["resolved"]["direct"]["status"],"rotation_not_preserved")
        self.fit["triplet_weights"] = [1.,1.]
        with self.assertRaisesRegex(ValueError,"normalization"):
            self.evaluate()
