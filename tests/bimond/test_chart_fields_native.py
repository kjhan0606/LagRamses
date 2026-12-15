"""Exercise compiled chart-to-mesh conversion with two independent phases."""
import ctypes
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np

from lattice_chart import kernel


class NativeFields(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        src = Path(__file__).resolve().parents[2]/"patch"/"lagRamses"
        cls.lib = Path(folder.name)/"chart.so"
        subprocess.run(["gfortran","-std=f2008","-fcheck=all","-ffpe-trap=invalid,zero","-O2","-fPIC","-shared",
                        src/"bimond_chart.f90",src/"bimond_chart_fields.f90","-o",cls.lib],cwd=folder.name,check=True)
        cls.evaluate = ctypes.CDLL(str(cls.lib)).bimond_chart_fields_at
        integer = np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
        real = np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
        cls.evaluate.argtypes = [ctypes.c_int]*3+[integer]*2+[real]*3
        cls.evaluate.restype = ctypes.c_int

    def setUp(self):
        self.modes = np.array([[1,0,0],[-1,2,-3]],dtype=np.int32)
        self.phase = np.array([.31,-.8])
        self.amplitudes = np.random.default_rng(801).normal(size=(2,2,3))

    def mesh(self,n):
        cells = np.indices((n,n,n),dtype=np.int32)[::-1].reshape(3,-1).T.copy()
        out = np.full((len(cells),2,10),np.nan)
        status = self.evaluate(n,len(cells),2,cells,self.modes,self.phase,self.amplitudes,out)
        self.assertEqual(status,0)
        return out.reshape(n,n,n,2,10)

    def test_conservation_and_restriction(self):
        coarse = self.mesh(8)
        fine = self.mesh(16)
        np.testing.assert_allclose(fine.mean(axis=(0,1,2)),0.,atol=2.e-13)
        div = sum(16*(fine[...,1+j]-np.roll(fine[...,1+j],1,axis=2-j)) for j in range(3))
        np.testing.assert_allclose(fine[...,0],-div,atol=3.e-13)
        for slot in range(10):
            sl = [slice(None)]*7
            if slot:
                sl[5-2*((slot-1)%3)] = slice(1,2)
            avg = fine[...,slot].reshape(8,2,8,2,8,2,2)[tuple(sl)].mean(axis=(1,3,5))
            np.testing.assert_allclose(coarse[...,slot],avg,atol=3.e-13)

    def test_from_compiled_chart(self):
        # Independent Fourier extraction includes the cell-centre and upper-face offsets.
        n,box = 16,2.5
        rng = np.random.default_rng(3)
        for i,m in enumerate(self.modes):
            k = 2*np.pi*np.linalg.norm(m)/box
            step = kernel(self.lib,m,n,box)
            state,acc = step(.4,.7,k,rng.normal(size=(12,12)),rng.normal(size=(2,12)),np.eye(12))
            self.amplitudes[i] = np.column_stack([state[:2,2],state[2:4,2],acc[:,2]])
        spectrum = np.fft.fftn(self.mesh(n),axes=(0,1,2),norm="forward")
        for m,phase,amp in zip(self.modes,self.phase,self.amplitudes):
            coeff = spectrum[tuple(m[::-1])]
            center = np.exp(1j*(phase+np.pi*m.sum()/n))/2
            window = np.prod(np.sinc(m/n))
            length = np.linalg.norm(m)
            np.testing.assert_allclose(coeff[:,0],-2*np.pi*length*amp[:,0]*center*window,atol=1.e-13)
            for j in range(3):
                face = center*np.exp(1j*np.pi*m[j]/n)*window/np.sinc(m[j]/n)
                np.testing.assert_allclose(coeff[:,1+j::3],-1j*face*(m[j]/length)*amp,atol=1.e-13)

    def test_particle_projection(self):
        from chart_cells import divergence
        from chart_particles import vertex_fields,particles,cic_tangent
        from verify_bimond_two_sector import deposit
        for n in (9,16):
            cube = self.mesh(n)
            vertices = vertex_fields(cube)
            eps = .04/(n*np.max(abs(vertices)))
            x,u,f = particles(vertices,eps)
            np.testing.assert_allclose(u,eps*vertices[:,:,1])
            np.testing.assert_allclose(f,eps*vertices[:,:,2])
            self.assertTrue(np.all((x>=0)&(x<1)))
            self.assertTrue(np.any(x[:,0]>.9))
            for sector in (0,1):
                state = cube[...,sector,:]
                for j,target in enumerate((state[...,0],-divergence(state[...,4:7]),
                                           -divergence(state[...,7:10]))):
                    np.testing.assert_allclose(cic_tangent(vertices[sector,:,j]),target,atol=3.e-12)
                # The native deposit uses XYZ storage. Its central difference
                # has only a quadratic error term inside the same CIC stencil.
                def density(h):
                    pos = particles(vertices,h)[0][sector]
                    rho = deposit(pos,1./n**3,n).T
                    self.assertAlmostEqual(rho.mean(),1.)
                    return rho
                def derivative(h):
                    return (density(h)-density(-h))/(2*h)
                full,half = derivative(eps),derivative(.5*eps)
                np.testing.assert_allclose((4*half-full)/3,state[...,0],atol=5.e-10,rtol=0.)
                err = [abs(density(h)-1.-h*state[...,0]).max() for h in (eps,eps*.5)]
                self.assertTrue(3.8<err[0]/err[1]<4.2)
            with self.assertRaisesRegex(ValueError,"stencil"):
                particles(vertices,1./(n*np.max(abs(vertices[:,:,0]))))

    def test_particle_rejects_inconsistent_counts_and_nyquist(self):
        from chart_particles import vertex_fields
        data = self.mesh(8)
        data[0,0,0,1,0] += 1.
        with self.assertRaises(AssertionError):
            vertex_fields(data)
        data = self.mesh(8)
        data[...,0,4] += (-1.)**np.arange(8)[:,None,None]
        with self.assertRaisesRegex(ValueError,"Nyquist"):
            vertex_fields(data)

    def test_transaction(self):
        out = np.full((1,2,10),42.)
        for mode in ((0,0,0),(0,4,1),(-4,1,1)):
            self.modes[1] = mode
            self.assertNotEqual(self.evaluate(8,1,2,np.zeros((1,3),np.int32),self.modes,
                                              self.phase,self.amplitudes,out),0)
            np.testing.assert_array_equal(out,42.)

    def test_all_columns(self):
        from chart_field_replay import replay
        from test_chart_replay import example
        report = example()
        rows = replay(report,self.lib)["steps"]
        self.assertEqual([(r["branch"],r["epoch"]) for r in rows],[(1,1),(1,2),(-1,1),(-1,2)])
        report["cases"][0]["chart_transport"] = dict(status="unresolved_chart",epoch=1)
        self.assertEqual([r["branch"] for r in replay(report,self.lib)["steps"]],[-1,-1])

    def test_signed_endpoints(self):
        from chart_field_replay import replay
        from test_chart_replay import example
        data = example()
        result = replay(data,self.lib,particle_check=True)
        self.assertEqual(result["endpoint_status"],"matched")
        for row in result["steps"]:
            for field in row["vertex_cic_tangent"].values():
                self.assertEqual(field["ordinary_minus_twin"]["status"],"matched")
        sample = data["cases"][0]["samples"][1]
        sample["ordinary_volume_chart"]["twin_dz_dtau"][9] += 2
        result = replay(data,self.lib,particle_check=True)
        self.assertEqual(result["endpoint_status"],"mismatch")
        first,last = result["steps"][:2]
        diff = "ordinary_minus_twin"
        self.assertAlmostEqual(first["endpoint"]["count_rate"][diff]["signed_errors"][9],-2*10*.7**2)
        self.assertEqual(last["endpoint"]["count_rate"][diff]["status"],"matched")
        self.assertAlmostEqual(first["vertex_cic_tangent"]["count_rate"][diff]["signed_errors"][9],-2*10*.7**2)
        data["cases"][0]["chart_transport"] = dict(status="unresolved_chart",epoch=1)
        self.assertEqual(replay(data,self.lib)["endpoint_status"],"unresolved")

    def test_cancellation(self):
        from chart_field_replay import endpoint
        from test_chart_replay import example
        sample = example()["cases"][0]["samples"][1]
        chart = sample["ordinary_volume_chart"]
        chart["twin_count"] = chart["ordinary_count"].copy()
        row = endpoint(sample,10,np.zeros((2,3,12)))["count"]["ordinary_minus_twin"]
        self.assertIsNone(row["relative"])
        self.assertEqual(row["status"],"unresolved")
