import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from paired_initial_force import compare, fine_poisson


class InitialForce(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        # Analytic stencil fixture. The separate source tests use actual GRAFIC records.
        mocked = patch("paired_initial_force.audit",return_value={})
        mocked.start()
        self.addCleanup(mocked.stop)
        self.a = float(np.float32(.02))
        h0 = float(np.float32(67.36))
        self.unit = self.a*float(np.float32(25/.6736))*3.08e22/(self.a**2*3.08e19/h0)**2
        data = []
        rng = np.random.default_rng(81)
        for lev in (4,5):
            n = 2**lev
            xyz = np.indices((16 if lev==4 else 8,)*3).reshape(3,-1).T+(12 if lev==5 else 0)
            center = (xyz+.5)/n
            leaf = np.ones(len(xyz),bool)
            if lev==4:
                leaf &= ~np.all((xyz>=6)&(xyz<10),axis=1)
            k = np.array([-2,1,3])*2*np.pi
            phase = center@k
            # Independent Fourier symbol of the fourth-order gradient.
            vector = np.sin(phase[:,None])*n*(8*np.sin(k/n)-np.sin(2*k/n))/6
            phi = 1.e-6*np.cos(phase)
            vector *= 1.e-6
            rho = 1+phi*(2*n**2*np.sum(np.cos(k/n)-1))/(1.5*float(np.float32(.315))*self.a)
            rows = np.column_stack((xyz,leaf,phi,vector,rho))
            rng.shuffle(rows)
            np.savetxt(self.root/f"paired_force_{lev}.tsv",rows,header=f"{self.a} {self.unit} 1.0")
            state = np.zeros((len(xyz),13))
            state[:,1],state[:,2:5],state[:,5],state[:,10:13] = lev,center,1/n,vector
            data.append(state[leaf])
        raw = np.vstack(data)
        other = raw.copy()
        other[:,10:13] *= -2
        rng.shuffle(other)
        self.states = {"newtonian":[raw],"qumond":[other]}

    def test_phase_and_sign(self):
        result = compare(self.root,self.states,self.a,inputs=self.root)
        json.dumps(result,allow_nan=False)
        self.assertEqual(result["native_gradient"][4]["checked"],4096)
        self.assertEqual(result["native_gradient"][5]["checked"],64)
        for count in ("216","64"):
            stats = result["native_gradient"][5]["poisson"][count]
            self.assertLess(stats["relative_l2"],1.e-12)
            self.assertAlmostEqual(stats["flux_minus_source"],0.,places=15)
        self.assertEqual(result["regions"]["fine_boundary"]["leaves"],448)
        for row in result["regions"].values():
            self.assertAlmostEqual(row["qumond_over_lcdm"]["alignment"],-1.)
            self.assertAlmostEqual(row["qumond_over_lcdm"]["rms_ratio"],2.)
            self.assertAlmostEqual(row["qumond_over_newtonian"]["gap_rms_m_s2"]/row["rms_m_s2"]["lcdm"],3.)

    def test_nonperiodic_patch(self):
        # A constant local overdensity produces net flux even at zero local variance.
        x,y,z = np.indices((8,)*3)/32
        phi = x*x+2*y*y+3*z*z+x*y
        coeff = 1.5*float(np.float32(.315))*self.a
        rho = np.full_like(phi,1+12/coeff)
        rho[0] += 90
        for count,row in fine_poisson(phi,rho,self.a,1.).items():
            self.assertAlmostEqual(row["outward_phi_flux"],12*int(count)/32**3)
            self.assertLess(row["relative_l2"],1.e-14)
        rho[1,2,3] += 1/coeff
        stats = fine_poisson(phi,rho,self.a,1.)
        self.assertAlmostEqual(stats["216"]["flux_minus_source"],-1/32**3)
        self.assertAlmostEqual(stats["216"]["max_abs"],1.)
        self.assertLess(stats["64"]["relative_l2"],1.e-14)

    def test_bad_force_or_clock(self):
        with self.assertRaises(AssertionError):
            compare(self.root,self.states,self.a*1.01,inputs=self.root)
        path = self.root/"paired_force_4.tsv"
        rows = np.loadtxt(path)
        rows[:,5] *= -1
        np.savetxt(path,rows,header=f"{self.a} {self.unit} 1.0")
        with self.assertRaisesRegex(ValueError,"gradient"):
            compare(self.root,self.states,self.a,inputs=self.root)
