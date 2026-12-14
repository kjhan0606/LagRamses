from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np

from compiled_chart import kernel
from chart_replay import compare
from test_chart_replay import example


class CompiledChart(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        lib = Path(folder.name)/"chart.so"
        source = Path(__file__).resolve().parents[2]/"patch/lagRamses/bimond_chart.f90"
        subprocess.run(["gfortran","-std=f2008","-O2","-fcheck=all","-fPIC","-shared",str(source),"-o",str(lib)],
                       cwd=folder.name,check=True)
        cls.advance = staticmethod(kernel(lib))

    def test_two_steps(self):
        data = example()
        data["cases"][0]["samples"][1]["ordinary_volume_chart"]["ordinary_dz_dtau"][2] += 5
        out = compare(data,self.advance)
        for case in out["cases"]:
            for step in case["steps"]:
                self.assertLess(step["fortran_max_scaled_difference"],1.e-12)
                np.testing.assert_allclose(step["fortran_endpoint_scaled_errors"],step["scaled_row_errors"],atol=1.e-12)
        self.assertGreater(out["cases"][0]["steps"][0]["max_abs_error_difference"],.1)

    def test_mixed_auxiliary_coordinates(self):
        rng = np.random.default_rng(381)
        t,x = rng.normal(size=(2,12,12))
        f = rng.normal(size=(2,12))
        first = x.copy()
        y,acc = self.advance(.25,.75,10.,t,f,x)
        np.testing.assert_array_equal(first,x)
        box = 2*np.pi/10
        first[:2] *= -2*np.pi
        first[2:4] *= box/.25**2
        result = t@first
        np.testing.assert_allclose(acc,f@result*.75**4/box,atol=1.e-12)
        result[:2] /= -2*np.pi
        result[2:4] *= .75**2/box
        np.testing.assert_allclose(y,result,atol=1.e-12)

    def test_bad_clock_and_rank(self):
        x = np.eye(12)
        for a in [0.,-1.,float("nan")]:
            with self.assertRaises(ValueError):
                self.advance(a,1.,10.,x,x[:2],x)
        case = example()
        case["cases"][1]["chart_transport"] = dict(status="unresolved_chart",epoch=1)
        self.assertEqual(compare(case,self.advance)["cases"][1]["status"],"unresolved_chart")
