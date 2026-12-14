import unittest
from unittest.mock import patch
from pathlib import Path
from tempfile import TemporaryDirectory
import struct
import hashlib
import json

import numpy as np
from scipy.io import FortranFile

import qumond_parent_spectra as spec


class Spectra(unittest.TestCase):
    def test_native_grafic_axes_and_velocity_sign(self):
        n = 8
        mask,wave,k,w = spec.lattice(n,spec.BOX)
        self.assertEqual(w.sum(),(n-1)**3-1)
        z,y,x = np.indices((n,n,n))
        phase = 2*np.pi*(x-2*y+3*z)/n
        def write_read(field):
            with TemporaryDirectory() as tmp:
                path = Path(tmp)/"field"
                header = struct.pack("<3i9f",n,n,n,spec.BOX/.6736/n,0,0,0,.02,.315,.685,67.36,.0493017)
                with FortranFile(path,"w") as f:
                    f.write_record(np.frombuffer(header,dtype=np.uint8))
                    for plane in field:
                        f.write_record(plane.astype("<f4"))
                with patch.object(spec,"N",n):
                    return spec.modes(path,mask,.315)
        d = write_read(np.cos(phase))
        self.assertAlmostEqual(float(w @ abs(d)**2),.5,places=6)
        vel = write_read(-np.sin(phase))
        t = sum(-1j*q*vel*i for q,i in zip(wave,(1,-2,3)))/(14*2*np.pi/spec.BOX)
        self.assertLess(spec.correlations(d,t,w)["residual_over_second_rms"],1.e-6)
        self.assertAlmostEqual(spec.correlations(d,-t,w)["correlation"],-1.)

    def test_signed_transfer_with_nodes(self):
        phase = np.array([1+2j,-3j,2+1j])
        td = np.array([-1.,0.,2.])
        tt = np.array([3.,-1.,0.])
        a = (phase,phase,np.ones(3),np.ones(3),4.)
        b = (phase*td,phase*tt,td,tt,2.)
        result = spec.shell(dict(lcdm=a,qumond=b),np.ones(3),np.ones(3),2.)
        self.assertLess(result["qumond"]["P_delta_theta"],0.)
        self.assertAlmostEqual(result["qumond"]["P_velocity_longitudinal"],4*result["qumond"]["P_theta"])
        for key in ("density_cross_multiplied","theta_cross_multiplied"):
            self.assertEqual(result["qumond_vs_lcdm"][key]["residual_over_second_rms"],0.)
        b = (-phase*td,phase*tt,td,tt,2.)
        result = spec.shell(dict(lcdm=a,qumond=b),np.ones(3),np.ones(3),2.)
        self.assertEqual(result["qumond"]["delta_Ttheta_vs_theta_Tdelta"]["correlation"],-1.)

    def test_common_primordial_scaling(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            norm = dict(reference=dict(force_pnorm=1.))
            for branch,name,factor in (("lcdm","lcdm",2.),("qumond","qumond_baryon_only_gr",3.)):
                path = root/(branch+"_transfer_out_z49.dat")
                np.savetxt(path,np.column_stack(([.01,1.,10.],np.ones((3,12)))))
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                norm[name] = dict(archive_sha256={path.name:digest},omega_m=.3,music_pnorm=factor**2,
                                  target_vfact_km_s_per_Mpc_h=factor,music_vfact_km_s_per_Mpc_h=1.,vfact_scale=factor)
            def fake_modes(path,mask,omega):
                factor = 2. if "ics_lcdm" in path.parts else 3.
                n = 8
                _,wave,k,_ = spec.lattice(n,spec.BOX)
                if path.name=="ic_deltab":
                    return factor*np.ones_like(k,dtype=complex)
                return 1j*factor*wave["xyz".index(path.name[-1])]/k**2
            with patch.object(spec,"N",8), patch.object(spec,"EDGES",(0.,.5,2.)), patch.object(spec,"modes",fake_modes):
                report = spec.run(root,norm)
            json.dumps(report,allow_nan=False)
            for band in report["bands"]:
                pair = band["spectra"]["qumond_vs_lcdm"]
                for entry in pair.values():
                    self.assertLess(entry["residual_over_second_rms"],1.e-14)
                for branch in ("lcdm","qumond"):
                    self.assertAlmostEqual(band["spectra"][branch]["P_delta"],spec.BOX**3)
                    self.assertAlmostEqual(band["spectra"][branch]["P_theta"],spec.BOX**3)

    def test_no_extrapolation(self):
        table = np.array([[1.,-1.],[2.,0.],[4.,1.]])
        np.testing.assert_allclose(spec.spline(table,1,np.array([1.,2.,4.])),table[:,1])
        with self.assertRaises(ValueError):
            spec.spline(table,1,np.array([5.]))
