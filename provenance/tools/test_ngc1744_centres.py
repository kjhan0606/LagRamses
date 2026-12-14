"""Exercise the four-case experiment on artificial maps with a tiny periodic grid."""
import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from ngc1744_centres import beam_comparison, differences, experiment, run
from ngc1744_beam_transfer import apertures
from ngc1744_centre_grids import compare, repeat


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class CentresTest(unittest.TestCase):
    def test_missing_and_reversals(self):
        rows = [[dict(r=1,x=value)] for value in (1.,2.,-1.,3.)]
        row, = differences(rows,"x",("r",))
        self.assertEqual([row[k] for k in ("translation","reconstruction","normalization","total")],
                         [1.,-3.,4.,2.])
        self.assertFalse(row["same_nonzero_sign"])
        rows[1][0]["x"] = None
        row, = differences(rows,"x",("r",))
        self.assertIsNone(row["same_nonzero_sign"])
        self.assertIsNone(row["translation"])
        self.assertIsNone(row["reconstruction"])
        self.assertEqual(row["total"],2.)
        rows[2][0]["r"] = 2
        with self.assertRaises(ValueError):
            list(differences(rows,"x",("r",)))

    def test_pipeline(self):
        def small(args):
            self.assertEqual(args.mesh,256)
            args.mesh = 32
            run(args)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"apertures.csv").write_text(
                "aperture_semimajor_arcsec,p3_corrected_mJy,area_restored_mJy\n199.5,100,100\n")
            for centre,flux,dx in [("HI",[45.,45.],0.),("P3",[40.,60.],10.)]:
                np.savez(root/f"{centre}_light.npz",major_arcsec=[-55.,55.],minor_arcsec=[0.,0.],
                         harmonic=flux,harmonic_circular=np.full(2,np.mean(flux)),origin_in_hi_disc_arcsec=[dx,0.])
            xy = apertures().reshape(-1,2)
            from ngc1744_disc import redistribute, EDGES
            signed = np.full(len(xy),1.e9/len(xy))
            signed[5] *= -2
            positive,totals,_ = redistribute(np.hypot(*xy.T),signed,EDGES)
            np.savez(root/"r00_t00.npz",major_arcsec=xy[:,0],minor_arcsec=xy[:,1],distance_mpc=9.3,
                     signed_hi_msun=signed,hi_msun=positive,annular_hi_msun=totals)
            out = root/"products"
            with patch("ngc1744_centres.run",side_effect=small):
                experiment(root,root,out,ml=.5,star_height=.3,gas_height=.2)
            terms = read(out/"ray_terms.csv")
            self.assertEqual(len(terms),4*36)
            self.assertEqual({row["scenario"] for row in terms},{"base_"+c for c in "ABCD"})
            for row in terms:
                if row["max_ray_mismatch_dex"]:
                    parts = ("empirical_minus_newton","simple_minus_empirical","vector_minus_simple",
                             "origin_order","qumond_minus_local")
                    self.assertAlmostEqual(sum(float(row[k+"_m_s2"]) for k in parts),
                                           float(row["qumond_minus_nfw_m_s2"]),delta=1e-23)
            budgets = read(out/"budgets.csv")
            self.assertEqual([row["case"] for row in budgets],list("ABCD"))
            self.assertAlmostEqual(float(budgets[3]["stars"])/float(budgets[0]["stars"]),.9)
            self.assertLess(float(budgets[3]["m200"]),float(budgets[0]["m200"]))
            for filename,count in [("bends_dex",108),("opposite_m_s2",18)]:
                rows = read(out/(filename+".csv"))
                self.assertEqual(len(rows),count)
                valid = [r for r in rows if r["same_nonzero_sign"]]
                self.assertTrue(valid)
                for row in valid:
                    self.assertAlmostEqual(sum(float(row[k]) for k in ("translation","reconstruction","normalization")),
                                           float(row["total"]),delta=1e-13 if count==108 else 1e-23)

            beams = [dict(configuration=name,restoring_beam_arcsec=[width,width],restoring_beam_pa_deg=0.)
                     for name,width in (("r00_t00",6.),("r10_t00",12.))]
            beam_comparison(root,out,beams)
            cases = read(out/"beam_cases.csv")
            self.assertEqual(len(cases),72)
            self.assertTrue(any(abs(float(r["clipped_control_smoothed_los_kms"])-
                                    float(r["control_smoothed_los_kms"]))>1e-9
                                for r in cases if r["control_smoothed_los_kms"] and
                                r["clipped_control_smoothed_los_kms"]))
            changes = read(out/"beam_changes.csv")
            self.assertEqual(len(changes),108)
            for before,after in zip(changes[::2],changes[1::2],strict=True):
                self.assertEqual(before["middle_kpc"],after["middle_kpc"])
                values = [row[k] for row in (before,after) for k in "ABCD"]
                signs = {np.sign(float(v)) for v in values if v}
                expected = str(signs in ({1},{-1})) if all(values) else ""
                self.assertEqual(after["same_sign_across_beam_and_centres"],expected)
            self.assertTrue(any(r["smoothed_gap_los_kms"] for r in cases))

            def scaled(args):
                self.assertEqual(args.mesh,512)
                args.mesh = 64
                run(args)

            grids = root/"grids"
            with patch("ngc1744_centres.run",side_effect=scaled), patch(
                    "ngc1744_centre_grids.GRIDS",((32,64.),(64,64.),(64,128.))):
                repeat(out,root,grids,beams)
            self.assertEqual(len(read(grids/"ray_terms.csv")),12*36)
            self.assertEqual(len(read(grids/"beam_changes.csv")),108*8)
            for row in read(grids/"opposite_m_s2.csv"):
                self.assertAlmostEqual(float(row["mesh_shift"]),float(row["fine"])-float(row["base"]),delta=1e-24)
                self.assertAlmostEqual(float(row["box_shift"]),float(row["wide"])-float(row["base"]),delta=1e-24)

    def test_grid_missing_and_reversal(self):
        rows = [[dict(r,statistic="gap",middle_kpc="3",translation="",reconstruction="",normalization="",total="")]
                for r in (dict(A="1",B="-2",C="",D="0"),dict(A="2",B="2",C="2",D="3"),
                          dict(A="3",B="-1",C="4",D="1"))]
        a,b,c,d,*_ = list(compare(rows))
        self.assertTrue(a["same_nonzero_sign"])
        self.assertFalse(b["same_nonzero_sign"])
        self.assertIsNone(c["same_nonzero_sign"])
        self.assertIsNone(c["mesh_shift"])
        self.assertFalse(d["same_nonzero_sign"])
        rows[2][0]["middle_kpc"] = "4"
        with self.assertRaisesRegex(ValueError,"apertures"):
            list(compare(rows))
