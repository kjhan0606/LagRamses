"""Finite supercomoving drift using the lagCAMB canonical integrator on a manufactured history."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from current_units import C_KMS, CurrentUnits
from test_current_units import DRIVER, SRC


@unittest.skipUnless(os.environ.get("BIMOND_LAGCAMB"),"set BIMOND_LAGCAMB to revision 691abf9")
class IntervalTest(unittest.TestCase):
    def test_expanding_drift(self):
        repo = Path(os.environ["BIMOND_LAGCAMB"])
        tests = repo/"fortran/tests"
        for file,expected in (
            (tests/"verify_bimond_coupled_twin.py","4f5a8150518572f6fb5120a7f52f758384b33847e30ba47b2a6a8c6449f7fc77"),
            (repo/"camb/bimond_history.py","3834606a6859b721fc42972075de8809503ccb263ede6e792da1cb380a0f5aec")):
            self.assertEqual(hashlib.sha256(file.read_bytes()).hexdigest(),expected)
        with patch.object(sys,"path",[str(tests),*sys.path]):
            import verify_bimond_coupled_twin as verifier
        mp = verifier.mp
        # B=1, k=2pi. a^-2=4-t, X/b^2=1+t, p=1+t^2, transformed shift=t.
        k = 2*np.pi
        href = 73.e5/3.08e24
        def operator(t):
            return SimpleNamespace(system=SimpleNamespace(symbols={s:s for s in ("a","b","X","k")}),
                                   background=dict(a=1/mp.sqrt(4-t),b=1,X=1+t,k=k))
        def evaluate(t):
            basis = mp.zeros(12,1)
            basis[1] = 2*t/(k*(1+t))
            basis[6] = -k*t/3
            return basis,None

        with mp.workdps(60), patch.object(verifier.history,"shift_and_rate",return_value=(mp.zeros(2,1),None)):
            steps = [SimpleNamespace(start=mp.mpf(i),width=mp.mpf(1),evaluate=evaluate) for i in range(2)]
            track = SimpleNamespace(dps=60,stage_count=3,steps=steps,background=SimpleNamespace(operator=operator))
            paths = verifier.canonical_drift(track,mp.matrix([1]))

        def sample(t):
            # Independent primitives of ordinary velocity -t and twin velocity 1+t^2+t^3.
            ordinary = -t*t/2
            twin = t+t**3/3+t**4/4
            chart = dict(ordinary_count=[.1-k*ordinary],twin_count=[-.2-k*twin],
                         ordinary_dz_dtau=[-t],twin_dz_dtau=[1+t*t+t**3])
            return dict(tau=t,canonical_drift=paths[t],ordinary_volume_chart=chart,
                        transport=dict(volume_ordinary_count=dict(integral=[-k*ordinary])))

        statement, = [line for line in (SRC/"move_fine.kjhan.f90").read_text().splitlines()
                      if line.strip().startswith("new_xp(j,idim)=xp(ind_part(j),idim)+new_vp")]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"probe.f90").write_text(DRIVER.replace("@DRIFT@",statement))
            subprocess.run(["gfortran","-fcheck=all","probe.f90",SRC/"units.f90","-o","probe"],cwd=root,check=True)
            total = np.zeros(2)
            for i in range(2):
                a = 1/np.sqrt(4-i)
                box = C_KMS*.68/73
                u = CurrentUnits(a,href,a*box/.68*3.08e24,a*a*3.08e24/68.e5)
                result = u.interval(sample(i),sample(i+1),k,16)
                self.assertAlmostEqual(result["dt_code"],(3.5-i)*68/73)
                self.assertAlmostEqual(result["free_factor_ratio"],(1.5+i)/(3.5-i))
                np.testing.assert_allclose(result["count_error"],0.,atol=2.e-13)
                args = f"T {a} 68 {box} 1 1\n0 0 "
                args += " ".join(map(str,[*result["mean_drift"][:,0],result["dt_code"]]))+"\n"
                output = subprocess.check_output(["./probe"],input=args,text=True,cwd=root)
                values = np.fromstring(output,sep=" ")
                np.testing.assert_allclose(values[:2],[u.length_cm,u.time_s],rtol=2.e-15)
                total += values[3:]
            np.testing.assert_allclose(total,[-2,2+8/3+4],rtol=1.e-14)
            full = u.interval(sample(0),sample(2),k,16)
            np.testing.assert_allclose(full["offset"][:,0],total,rtol=1.e-14)
            # Integral of (3-2t)(1+t^2) from 0 to 2 equals 2.
            self.assertAlmostEqual(full["wrong_twin_clock_count_bias"][0],-2*k)
            # A displaced endpoint count must leave a signed residual, even with identical integrals.
            altered = sample(2)
            altered["ordinary_volume_chart"]["twin_count"][0] += .125
            self.assertAlmostEqual(u.interval(sample(0),altered,k,16)["count_error"][1,0],-.125)
            with self.assertRaises(ValueError):
                u.interval(sample(1),sample(0),k,16)
