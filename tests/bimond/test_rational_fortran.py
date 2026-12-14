"""Small manufactured-array unit tests of the isolated native FFTW kernel."""
import hashlib
import os
import types
from pathlib import Path
import shutil
import sys
import subprocess
import tempfile
import unittest

import numpy as np

from rational_reference import solve
from test_rational_reference import fixture

DRIVER = """
program manufactured
implicit none
integer,parameter::n=8
integer::it,status
real(8)::a(n,n,n),b(n,n,n),phi(n,n,n),d(n,n,n),a0,err
open(10,file='source',access='stream',form='unformatted',status='old')
read(10)a,b,a0
close(10)
call bimond_rational_grid(n,a,b,a0,phi,d,it,err,status)
print *,status,it,err
if(status/=0)stop 1
open(10,file='fields',access='stream',form='unformatted',status='new')
write(10)phi,d
close(10)
end program
"""


class Kernel(unittest.TestCase):
    def setUp(self):
        if not shutil.which("gfortran"):
            self.skipTest("needs gfortran")
        prefix = Path(os.environ.get("BIMOND_FFTW_PREFIX",sys.prefix))
        if not (prefix/"include/fftw3.f03").exists():
            self.skipTest("Set BIMOND_FFTW_PREFIX to a compatible FFTW installation")
        src = Path(__file__).resolve().parents[2]/"patch/lagRamses/bimond_rational.f90"
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root/"driver.f90").write_text(DRIVER)
        subprocess.run(["gfortran","-fcheck=all","-O1",str(src),"driver.f90",
                            f"-I{prefix}/include",f"-L{prefix}/lib",f"-Wl,-rpath,{prefix}/lib","-lfftw3","-o","driver"],
                           cwd=self.root,check=True)

    def kernel(self, name, u, v, a0):
        case = self.root/str(name)
        case.mkdir()
        with (case/"source").open("xb") as stream:
            for x in (u,v):
                x.ravel(order="F").tofile(stream)
            np.array([a0]).tofile(stream)
        result = subprocess.run([self.root/"driver"],cwd=case,check=True,capture_output=True,text=True)
        status,count,err = result.stdout.split()
        self.assertEqual(int(status),0)
        self.assertEqual(int(count)==0,np.array_equal(u,v))
        self.assertLessEqual(float(err),1.e-9)
        phi,d = np.fromfile(case/"fields").reshape((8,8,8,2),order="F").transpose(3,0,1,2)
        return phi,d

    def test_sector_potentials(self):
        a,b,_,_,_ = fixture(8)
        for i,(u,v,a0) in enumerate(((a,b,.25),(b,a,.25),(a,a,.25),(a,b,200.))):
            phi,d = self.kernel(i,u,v,a0)
            ref = solve(u,v,1/8,a0)
            np.testing.assert_allclose(d,ref.difference_potential,atol=1.e-10,rtol=1.e-8)
            from rational_reference import fourth_order_force
            for field,expected in ((phi,ref.ordinary),(phi-d,ref.twin)):
                np.testing.assert_allclose(fourth_order_force(field,1/8),expected,atol=1.e-9,rtol=1.e-8)

    @unittest.skipUnless(os.environ.get("BIMOND_LAGCAMB"),"set BIMOND_LAGCAMB to lagCAMB checkout")
    def test_lagcamb_flux_and_sector_signs(self):
        # Load the exact algebraic diagnostic, without initializing a CAMB cosmology.
        path = Path(os.environ["BIMOND_LAGCAMB"])/"camb/bimond_history.py"
        source = path.read_bytes()
        self.assertEqual(hashlib.sha256(source).hexdigest(),
                         "fc7f5306505d55b6eceb1bcbed4d206b611d751374f9ebd95ba7d8cb7795f64c")
        history = types.ModuleType("lagcamb_flux")
        exec(compile(source,str(path),"exec"),history.__dict__)
        n = 8
        # A half-period antisymmetric face flux fixes the integration
        # constant in the periodic plane problem. Avoid zero-gradient faces.
        wave = np.sin(2*np.pi*(np.arange(n)+.5)/n)
        wave /= wave.max()
        def density(flux,axis):
            contrast = n*(flux-np.roll(flux,1))/(4*np.pi)
            line = contrast+2*np.max(abs(contrast))
            return np.broadcast_to(line.reshape(tuple(n if i==axis else 1 for i in range(3))),(n,)*3)
        for j,(a,b,a0) in enumerate(((2.,0.,1.),(0.,2.,.5),(3.,1.,.125),
                                      (1.e-5,0.,.25),(1.,100.,2.),(1.,1.,1.))):
            axis = j%3
            u,v = (density(x*a0*wave,axis) for x in (a,b))
            phi,d = self.kernel(j,u,v,a0)
            expected = np.array([[float(x.ordinary),float(x.twin)] for x in
                (history.spherical_force_limits(a*abs(w),b*abs(w))[0] for w in wave)])
            expected *= np.sign(wave[:,None])
            if a!=b:
                # Check M' in the lagCAMB action independently of its force helper.
                y = np.moveaxis(n*(np.roll(d,-1,axis)-d)/a0,axis,0)[:,0,0]
                action = history.SignedRationalInteraction()
                flux = [float(t*(1-2*action.jet(t*t)[1])) for t in y]
                np.testing.assert_allclose(flux,(a-b)*wave,rtol=5.e-8,atol=1.e-13)
            for k,potential in enumerate((phi,phi-d)):
                faces = np.moveaxis(n*(np.roll(potential,-1,axis)-potential)/a0,axis,0)
                np.testing.assert_allclose(faces,np.broadcast_to(expected[:,k,None,None],faces.shape),
                                           rtol=5.e-8,atol=1.e-11)
