"""Exercise the four-case experiment on artificial maps with a tiny periodic grid."""
import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from ngc1744_centres import beam_comparison, differences, experiment, run
from ngc1744_beam_transfer import apertures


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
            np.savez(root/"r00_t00.npz",major_arcsec=xy[:,0],minor_arcsec=xy[:,1],distance_mpc=9.3,
                     hi_msun=np.full(len(xy),1.e9/len(xy)),annular_hi_msun=[1.e9])
            out = root/"products"
            with patch("ngc1744_centres.run",side_effect=small):
                experiment(root,root,out,ml=.5,star_height=.3,gas_height=.2)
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
            changes = read(out/"beam_changes.csv")
            self.assertEqual(len(changes),108)
            for before,after in zip(changes[::2],changes[1::2],strict=True):
                self.assertEqual(before["middle_kpc"],after["middle_kpc"])
                values = [row[k] for row in (before,after) for k in "ABCD"]
                signs = {np.sign(float(v)) for v in values if v}
                expected = str(signs in ({1},{-1})) if all(values) else ""
                self.assertEqual(after["same_sign_across_beam_and_centres"],expected)
            self.assertTrue(any(r["smoothed_gap_los_kms"] for r in cases))
