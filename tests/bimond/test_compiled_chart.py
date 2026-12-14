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
        cls.library = lib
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

    def test_periodic_embeddings(self):
        from lattice_chart import replay
        result = replay(example(),self.library)
        self.assertEqual(len(result["embeddings"]),4)
        for row in result["embeddings"]:
            for branch in row["branches"]:
                self.assertEqual(len(branch["max_scaled_errors"]),2)
                self.assertLess(max(branch["max_scaled_errors"]),1.e-12)

    def test_two_modes_common_box(self):
        from lattice_chart import kernel
        rng = np.random.default_rng(103)
        box = 1.25
        for mode in [(0,1,0),(-2,3,1)]:
            wave = 2*np.pi*np.linalg.norm(mode)
            k = wave/box
            t,x = rng.normal(size=(2,12,12))
            f = rng.normal(size=(2,12))
            update = kernel(self.library,mode,16,box)
            state,acc = update(.2,.3,k,t,f,x)
            x[:2] *= -wave
            x[2:4] *= box/.2**2
            expected = t@x
            np.testing.assert_allclose(acc,f@expected*.3**4/box,atol=1.e-12)
            expected[:2] /= -wave
            expected[2:4] *= .3**2/box
            np.testing.assert_allclose(state,expected,atol=1.e-12)
            with self.assertRaises(ValueError):
                update(.2,.3,k*1.01,t,f,x)
        for mode in [(0,0,0),(0,8,0),(0,1.2,0),(0,1)]:
            with self.assertRaises(ValueError):
                kernel(self.library,mode,16,box)(.2,.3,k,t,f,x)

    def test_compiled_cell_transport(self):
        from chart_cells import realize,divergence
        from lattice_chart import kernel
        # Two coordinate clocks, nontrivial displacement and forces for both sectors.
        mode = (-1,2,3)
        k = 10.
        box = 2*np.pi*np.sqrt(14)/k
        advance = kernel(self.library,mode,16,box)
        state = np.eye(12)
        state[:2] /= -k*box
        state[2:4] *= .5**2/box
        direction = np.arange(1.,13.)/1000.
        z,y,x = (np.indices((16,)*3)+.5)/16
        density = np.cos(2*np.pi*(-x+2*y+3*z))*np.prod(np.sinc(np.array(mode)/16))
        case = example()["cases"][0]
        for i,step in enumerate(case["chart_transport"]["steps"],1):
            a = case["samples"][i]["scale_factor"]
            state,force = advance(case["samples"][i-1]["scale_factor"],a,k,
                                  step["transition"],step["force_from_state"],state)
            fields = realize(mode,16,state@direction,force@direction)
            for name,sector in zip(("ordinary","twin"),fields):
                chart = case["samples"][i]["ordinary_volume_chart"]
                num = np.dot(chart[name+"_count"],direction)
                rate = np.dot(chart[name+"_dz_dtau"],direction)
                acc = np.dot(case["samples"][i]["mesh_acceleration"][name],direction)
                np.testing.assert_allclose(sector["count"],num*density,atol=1.e-13)
                np.testing.assert_allclose(sector["count_rate"],-k*a**2*rate*density,atol=1.e-13)
                np.testing.assert_allclose(divergence(sector["acceleration"]),k*a**4*acc*density,atol=1.e-13)
