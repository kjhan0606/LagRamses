import hashlib
import json
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from scipy.io import FortranFile

import qumond_noise_replay as replay
import qumond_parent_spectra as spec


class AbsoluteReplay(unittest.TestCase):
    def test_signed_wave(self):
        n = 8
        mask,wave,k,w = spec.lattice(n,25.)
        z,y,x = np.indices((n,)*3)
        phase = 2*np.pi*(2*x-y+3*z)/n
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"noise"
            path.write_bytes(struct.pack("<3i",n,n,n)+np.cos(phase).T.astype("<f8").tobytes())
            white = replay.noise(path,mask,n)
            path.write_bytes(path.read_bytes()[:-1])
            with self.assertRaises(ValueError):
                replay.noise(path,mask,n)
        i = abs(white).argmax()
        np.testing.assert_allclose(np.array(wave)[:,i],np.array([2,-1,3])*2*np.pi/25)
        self.assertAlmostEqual(white[i].real,n**1.5/2)
        fields = dict(replay.prediction(white,k,wave,-1.,2.,.25,0.,3.,25.))
        amplitude = n**1.5/4*(2*np.pi/25)**1.5
        self.assertAlmostEqual(fields["ic_deltab"][i],-amplitude)
        for axis,j in zip("xyz",(2,-1,3)):
            self.assertAlmostEqual(fields["ic_velb"+axis][i],1j*6*amplitude*j*25/(14*2*np.pi))

    def test_raw_pair_and_rounding(self):
        n = 8
        raw = np.random.default_rng(22).normal(size=(n,)*3)
        # Independent full complex FFT in xyz order. Choose unit density gain.
        x,y,z = np.meshgrid(*([2*np.pi*np.fft.fftfreq(n,d=25/n)]*3),indexing="ij")
        k2 = x*x+y*y+z*z
        k2[0,0,0] = 1
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"work_lcdm").mkdir()
            (root/"work_lcdm/wnoise_0008.bin").write_bytes(struct.pack("<3i",n,n,n)+raw.astype("<f8").tobytes())
            norm = dict(reference=dict(n_s=0.))
            for branch,key,factor in (("lcdm","lcdm",3.),("qumond","qumond_baryon_only_gr",7.)):
                table = root/(branch+"_transfer_out_z49.dat")
                data = np.ones((3,12))
                data[:,0] = [.01,1.,10.]
                data[:,11] = -2.
                np.savetxt(table,data)
                norm[key] = dict(archive_sha256={table.name:hashlib.sha256(table.read_bytes()).hexdigest()},
                                 omega_m=.315,music_pnorm=(25/(n*2*np.pi))**3,music_vfact_km_s_per_Mpc_h=factor)
                folder = root/("ics_"+branch)/"level_008"
                folder.mkdir(parents=True)
                fields = {"ic_deltab":raw}
                for q,axis in zip((x,y,z),"xyz"):
                    fields["ic_velb"+axis] = np.fft.ifftn(-2j*factor*q*np.fft.fftn(raw)/k2).real
                for name,field in fields.items():
                    header = struct.pack("<3i9f",n,n,n,25/.6736/n,0,0,0,.02,.315,.685,67.36,.0493017)
                    with FortranFile(folder/name,"w") as stream:
                        stream.write_record(np.frombuffer(header,dtype=np.uint8))
                        for plane in field.T:
                            stream.write_record(plane.astype("<f4"))
            with patch.object(replay,"N",n),patch.object(spec,"N",n),patch.object(replay,"EDGES",(0.,.5,2.)):
                result = replay.run(root,norm)
                json.dumps(result,allow_nan=False)
                paired = result["paired_convergence"]
                for row in [paired["retained"],*paired["bands"]]:
                    for key in ("qumond_over_rounding","lcdm_over_rounding","pair_over_rounding"):
                        self.assertLess(row[key],1.)
                    self.assertAlmostEqual(row["relative_to_lcdm"],row["pair_over_rounding"]*row["pair_bound_over_lcdm"])
                for branch in result["branches"].values():
                    for field in branch["fields"].values():
                        self.assertLess(field["retained"]["residual_over_global_rounding_bound"],1)
                        self.assertAlmostEqual(field["retained"]["rms_ratio"],1.,places=6)
                # A common normalization error escapes field-to-field ratios.
                for key in ("lcdm","qumond_baryon_only_gr"):
                    norm[key]["music_pnorm"] *= 4
                for branch in replay.run(root,norm)["branches"].values():
                    for field in branch["fields"].values():
                        self.assertAlmostEqual(field["retained"]["rms_ratio"],.5,places=6)
                        self.assertGreater(field["retained"]["residual_over_global_rounding_bound"],1.e6)

    def test_signed_pair_at_nodes(self):
        k = np.array([.25,.4,.7,1.5])
        w = np.array([1.,2.,2.,1.])
        white = np.array([1j,2.,1-2j,-1.])
        tq,tl = np.array([0.,-1.,2.,1.]),np.array([-1.,3.,0.,2.])
        # Independent signed transfers, unequal normalizations and one
        # common gain error. A transfer node remains in each band.
        states = dict(qumond=(3*white*tq*2,tq,3.,.01),lcdm=(7*white*tl*2,tl,7.,.02))
        with patch.object(replay,"EDGES",(0.,.5,2.)):
            def compare():
                return replay.convergence_budget(states,white,k,w,0.,2*np.pi)
            result = compare()
            for row in [result["retained"],*result["bands"]]:
                self.assertAlmostEqual(row["relative_to_lcdm"],0.)
                self.assertAlmostEqual(row["qumond_error_over_common"],1.)
                self.assertAlmostEqual(row["signed_cross_over_common_power"],1.)
            states["qumond"][0][0] = 1j
            a,b = compare()["bands"]
            self.assertGreater(a["pair_over_rounding"],1.)
            self.assertAlmostEqual(b["pair_over_rounding"],0.)

    def test_cross_estimator(self):
        k = np.array([.25,.4,.7,1.5])
        w = np.array([1.,2.,2.,1.])
        white = np.array([1j,2.,1-2j,-1.])
        data,states = {},{}
        for name,f,t in (("qumond",3.,np.array([1.,-2.,3.,4.])),("lcdm",5.,np.array([2.,1.,-1.,3.]))):
            raw = white*t*f
            raw[2] += 1j
            states[name] = raw,t,f,.01
            data[name] = white,raw*7/f,np.ones(4),t,1.
        with patch.object(replay,"EDGES",(0.,2.)):
            result = replay.convergence_budget(states,white,k,w,0.,2*np.pi)
        old = dict(bands=[dict(modes=6,k_h_Mpc=[0.,2.],spectra=spec.shell(data,k,w,25.))])
        replay.verify_spectra(dict(paired_convergence=result),old)
        result["bands"][0]["relative_to_lcdm"] *= 2
        with self.assertRaises(AssertionError):
            replay.verify_spectra(dict(paired_convergence=result),old)
