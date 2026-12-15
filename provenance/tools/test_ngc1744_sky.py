import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from ngc1744_beam_transfer import apertures
from ngc1744_centres import run
from ngc1744_sky import SETTINGS, envelope, sweep


class SkyTest(unittest.TestCase):
    def test_interaction(self):
        rows = {name:[dict(middle_kpc=1,A=x,B=1,C=1,D=1,translation="",reconstruction="",
                           normalization="",total="")] for name,x in zip(SETTINGS,[1,2,3,1,3,5])}
        result = list(envelope(rows))
        self.assertEqual(result[0]["interaction"],2)
        self.assertTrue(result[-1]["same_nonzero_sign"])
        rows["mean_plus"][0]["D"] = -1
        self.assertFalse(list(envelope(rows))[-1]["same_nonzero_sign"])
        rows["harmonic_minus"][0]["C"] = ""
        joint = list(envelope(rows))[-1]
        self.assertEqual(joint["n_valid"],23)
        self.assertIsNone(joint["minimum"])
        self.assertIsNone(joint["same_nonzero_sign"])
        rows["mean_zero"][0]["middle_kpc"] = 3
        with self.assertRaisesRegex(ValueError,"apertures"):
            list(envelope(rows))

    def test_sweep(self):
        def small(args):
            args.mesh = 32
            run(args)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"apertures.csv").write_text(
                "aperture_semimajor_arcsec,p3_corrected_mJy,area_restored_mJy,sky_response_mJy_per_MJy_sr\n"
                "199.5,100,100,1000\n")
            (root/"geometry.json").write_text(json.dumps(dict(large_scale_sky_rms_MJy_sr=.003,
                                                       pixel_to_east_north_arcsec=[[1,0],[0,1]])))
            for centre,dx in [("HI",0.),("P3",10.)]:
                np.savez(root/f"{centre}_light.npz",major_arcsec=[-55.,55.],minor_arcsec=[0.,0.],
                         harmonic=[40.,60.],harmonic_circular=[50.,50.],mean=[45.,55.],
                         mean_circular=[50.,50.],origin_in_hi_disc_arcsec=[dx,0.])
            xy = apertures().reshape(-1,2)
            np.savez(root/"r00_t00.npz",major_arcsec=xy[:,0],minor_arcsec=xy[:,1],distance_mpc=9.3,
                     signed_hi_msun=np.full(len(xy),1.e9/len(xy)),hi_msun=np.full(len(xy),1.e9/len(xy)),annular_hi_msun=[1.e9])
            beams = [dict(configuration=name,restoring_beam_arcsec=[w,w],restoring_beam_pa_deg=0.)
                     for name,w in (("r00_t00",6.),("r10_t00",12.))]
            out = root/"products"
            with patch("ngc1744_centres.run",side_effect=small),patch("ngc1744_sky.GRIDS",((32,64.),)):
                sweep(root,root,out,beams,ml=.5,star_height=.3,gas_height=.2)
            tracer = json.loads((out/"los_tracer.json").read_text())
            self.assertEqual(set(tracer),{"full","0.03","0.05"})
            mixtures = json.loads((out/"los_tracer_mixtures.json").read_text())
            self.assertEqual(set(mixtures),set(tracer))
            for k,group in mixtures.items():
                for morph,item in group.items():
                    if tracer[k][morph]["status"]=="no_oriented_score":
                        self.assertEqual(item,dict(status="no_oriented_score"))
                    else:
                        self.assertEqual(len(item["empirical"]["rows"]),24)
            for group in tracer.values():
                for fit in group.values():
                    for row in fit.get("rows",[]):
                        self.assertAlmostEqual(row["shift_kms"],0.)
            report = json.loads((out/"los_margin.json").read_text())
            self.assertEqual(len(report["scenarios"]),24)
            self.assertTrue(report["resolved"]["triplets_kpc"])
            with (out/"beam_changes.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows),108*9)
            self.assertTrue(any(r["n_valid"]=="24" for r in rows))
            for key in ("sky_span_harmonic","fill_shift_zero","interaction"):
                self.assertTrue(any(abs(float(r[key]))>1e-9 for r in rows if r[key] and
                                    r["statistic"]=="smoothed_gap_los_kms"))
