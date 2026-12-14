import json
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.io import FortranFile

import lcdm_parent_source as source
import qumond_parent_spectra as spec


class Parent(unittest.TestCase):
    def test_paired_binary(self):
        n = 16
        z,y,x = np.indices((n,)*3)
        raw = sum(np.cos(2*np.pi*(m*x+y-z)/n) for m in (1,3,6))
        norm = dict(reference=dict(z=49,h=.6736,force_pnorm=(25/(2*np.pi*n))**3,n_s=0.),
                    lcdm=dict(omega_m=.315,music_pnorm=(25/(2*np.pi*n))**3,music_vfact_km_s_per_Mpc_h=8.,
                              target_vfact_km_s_per_Mpc_h=12.,vfact_scale=1.5),
                    qumond_baryon_only_gr=dict(omega_m=.0493017,music_pnorm=4*(25/(2*np.pi*n))**3))
        fb = .0493017/.315
        with tempfile.TemporaryDirectory() as tmp,patch.object(spec,"N",n):
            root = Path(tmp)
            (root/"work_lcdm").mkdir()
            (root/"work_lcdm/wnoise_0008.bin").write_bytes(struct.pack("<3i",n,n,n)+raw.T.astype("<f8").tobytes())
            k = 2*np.pi/25*np.sqrt(np.arange(1,50))
            table = np.ones((len(k)+2,13))
            table[:,0] = np.r_[.01,k,10.]
            table[:,12] = -72/(299792.458*table[:,0])
            table[:,[1,2,6,10,11]] = [3,1,3-2*fb,-4,2]
            np.savetxt(root/"lcdm_control_transfer_out_z49.dat",table)
            for branch,omega in (("lcdm",.315),("qumond",.0493017)):
                folder = root/("ics_"+branch)/"level_008"
                folder.mkdir(parents=True)
                fields = {"deltab":raw if branch=="lcdm" else -2*raw}
                if branch=="lcdm":
                    for axis,label in enumerate("xyz"):
                        shift = sum(-np.sin(2*np.pi*(m*x+y-z)/n)*25/(2*np.pi)*(m,1,-1)[axis]/(m*m+2)
                                    for m in (1,3,6))
                        for name,factor in (("posc",3),("velc",-32),("velb",16)):
                            fields[name+label] = shift*factor
                for name,data in fields.items():
                    header = struct.pack("<3i9f",n,n,n,25/.6736/n,0,0,0,.02,omega,1-omega,67.36,.0493017)
                    with FortranFile(folder/("ic_"+name),"w") as f:
                        f.write_record(np.frombuffer(header,dtype=np.uint8))
                        for plane in data:
                            f.write_record(plane.astype("<f4"))
            result = source.compare(root,norm,n)
            json.dumps(result,allow_nan=False)
            self.assertEqual(result["bands"][-1]["modes"],1418)
            for row in result["bands"]:
                for check in row["transfer_checks"].values():
                    self.assertLess(check["residual_over_second_rms"],1e-6)
                self.assertAlmostEqual(row["baryon_seed_vs_lcdm"]["correlation"],-1.)
                self.assertAlmostEqual(row["baryon_seed_vs_lcdm"]["rms_ratio"],fb/(3-2*fb))
            force = result["bands"][0]["acceleration_rms_m_s2"]["lcdm_gas"]
            k_m = 2*np.pi*np.sqrt(3)*.6736/(25*3.085677581491367e22)
            h0 = 67360/3.085677581491367e22
            self.assertAlmostEqual(force/(1.5*h0**2*50**2*.0493017/k_m/np.sqrt(2)),1.,places=6)

            relative = result["bands"][0]["gas_minus_cdm_km_s"]
            expected = 72/(np.sqrt(2)*k[2])
            self.assertAlmostEqual(relative["vector_rms"]/expected,1.,places=6)
            self.assertLess(relative["vector_error_vs_direct_rms"]/expected,1.e-6)
            self.assertLess(relative["transfer_disagreement_rms"]/expected,1.e-12)

    def test_transverse_and_signed_error_budget(self):
        wave = np.array([[1.,0.],[0.,-1.],[0.,0.]])
        weights = np.array([2.,1.])
        velocity = np.array([[2j,0.],[0.,3j],[1.,0.]])
        expected = np.array([3.,-3.])
        direct = np.array([2.,-3.])
        out = source.velocity_check(velocity,wave,expected,direct,weights)
        self.assertAlmostEqual(out["longitudinal_rms"]**2,17.)
        self.assertAlmostEqual(out["transverse_rms"]**2,2.)
        self.assertAlmostEqual(out["twice_error_cross_km2_s2"],-4.)
        self.assertAlmostEqual(out["vector_error_vs_direct_rms"]**2,2.)
        zeros = np.zeros_like(expected)
        out = source.velocity_check(velocity*0,wave,zeros,zeros,weights)
        self.assertEqual(out["vector_rms"],0.)
