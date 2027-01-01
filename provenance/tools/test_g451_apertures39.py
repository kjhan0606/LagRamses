"""Check both centre labels, aperture scaling and the change of mass fraction."""
from contextlib import chdir
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py

from g451_apertures39 import measure, split


class PeakCensus(unittest.TestCase):
    def test_periodic_shift_and_fixed_radius(self):
        with TemporaryDirectory() as tmp, chdir(tmp):
            path = Path("data_00005.h5")
            fine = (1-.05/.3)/8**12
            with h5py.File(path,"w") as f:
                f.create_group("header").attrs.update(dict(aexp=.025, h0=100., boxlen_ini=4.,
                    boxlen=1., levelmin=8, nstep_coarse=100, omega_b=.05, omega_m=.3))
                p = f.create_group("particles")
                p.attrs["npart_total"] = 2
                p["ptypep"] = [0,0]
                p["mass"] = [fine,8*fine]
                p["x_1"] = [.99,.10]
                p["x_2"] = p["x_3"] = [.5,.5]
            prior = [dict(radius_kpc=r,coarse_cdm_fraction=0.) for r in [8.,12.]]
            xyz = {m:[.99,.5,.5] for m in "lq"}
            old = dict(step=90,aexp=.02,box_kpc=80.,inventory=dict(cdm=2,fine_cdm=1))
            state = dict(step=100,aexp=.025,box_kpc=100.,peaks=dict(full=dict(xyz_box=[.01,.5,.5])))
            report = dict(stage="z39",preceding_stage="step621",scope="pair",models=dict(l=state,q=state))
            Path("snapshots.txt").write_text(f"z39 {path} q.h5\n")
            Path("report.json").write_text(json.dumps(report))
            Path("resolution.json").write_text(json.dumps(dict(models=dict(l=old),peak_centres_box=xyz)))
            Path("apertures.json").write_text(json.dumps(dict(profiles=dict(l=prior,q=prior),
                                                              peak_centres_box=xyz,step=90)))
            for m in "lq":
                result = measure(m)
                self.assertAlmostEqual(result["displacement_kpc"],2.)
                self.assertEqual(result["fixed_comoving"][0]["radius_kpc"],10.)
                a,b = (row["changes"] for row in result["decomposition"])
                self.assertEqual(a["total"],0.)
                self.assertAlmostEqual(a["recentring"],8/9)
                self.assertAlmostEqual(a["radius_change"],-8/9)
                self.assertAlmostEqual(b["fixed_comoving_sphere"],8/9)
                self.assertAlmostEqual(b["total"],8/9)
            state["step"] = 101
            Path("report.json").write_text(json.dumps(report))
            with self.assertRaisesRegex(ValueError,"Wrong matter content"):
                measure("l")

    def test_empty_spheres_do_not_measure_a_fraction(self):
        none = [dict(radius_kpc=1.,coarse_cdm_fraction=None)]
        self.assertIsNone(split(none,none,none,none)[0]["changes"])
        other = [dict(radius_kpc=2.,coarse_cdm_fraction=.1)]
        with self.assertRaisesRegex(ValueError,"radii"):
            split(none,none,other,none)
