import json
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np

from ddo154_channels import forward,reduce_line,synthesize
from ddo154_response import NODES


class Channels(unittest.TestCase):
    def test_mixed_lines(self):
        edges = np.arange(100.,-101.,-2.)
        centers = (edges[:-1]+edges[1:])/2
        cube = synthesize(np.array([1.,3.]),np.array([-18.,6.]),np.array([5.,7.]),
                          lambda a:np.array([a.sum()]),lambda a:a,edges)
        f,v,d = reduce_line(cube,centers,True)
        np.testing.assert_allclose(f,4.)
        np.testing.assert_allclose(v,0.,atol=1e-12)
        np.testing.assert_allclose(d**2,(25+3*49+18**2+3*6**2)/4+4/12,atol=1e-10)
        with self.assertRaises(ValueError):
            reduce_line(cube,centers,False)

    def test_order_and_nonuniform_width(self):
        edges = np.array([100.,0.,-5.,-100.])
        args = np.ones(1),np.zeros(1),np.full(1,5.),lambda a:a,lambda a:a
        np.testing.assert_allclose(synthesize(*args,edges)[:,0],[.5,.341344746,.158655254])
        with self.assertRaises(ValueError):
            synthesize(*args,edges[::-1])

    def test_forward_both_orientations(self):
        rings = np.repeat(np.arange(7),3)
        axis = np.tile([-.9,-.2,.7],7)
        r = NODES[rings+2]
        w = np.diff(np.eye(7),axis=0)[:2]
        edges = np.arange(54,-55,-1)*2.5+375.
        header = dict(edges_kms=edges.tolist(),velocity_kms=(edges[:-1]-1.25).tolist())
        models = []
        for i,name in enumerate(("qumond","a","b")):
            speed = 30.+.03*NODES+i*np.sin(NODES/50.)
            models.append(dict(box_kpc=64,mesh=1024,pressure=True,model=name,
                               stream_kms=speed.tolist(),apparent_kms=speed[2:9].tolist()))
        for sign in (-1,1):
            report = dict(systemic_kms=374.7,sense=sign,models=models)
            with patch.object(Path,"read_text",return_value=json.dumps(header)):
                forward((report,rings,axis,w),np.ones_like(r),r,r*axis,1.,lambda a:a,lambda a:a,
                        r*0+7,axis*(30.+.03*r),np.ones_like(r))
            self.assertEqual(len(report["channel_comparisons"]),2)
            for model in models:
                a,b,c = model["channels"]
                self.assertAlmostEqual(a["total_retained"],1.)
                self.assertLess(a["centroid_rms_kms"],1e-10)
                self.assertGreater(b["total_retained"],c["total_retained"])
                self.assertGreater(c["width_rms_kms"],a["width_rms_kms"])
