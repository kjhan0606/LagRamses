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

    def test_endpoint_gravity(self):
        from canonical_step import advance
        from rational_reference import fourth_order_force
        from verify_bimond_two_sector import deposit, interpolate
        from itertools import count
        calls = count()
        def gravity(t,x):
            densities = [deposit(q,np.array([.01]),8) for q in x]
            phi,d = self.kernel(next(calls),*densities,.01)
            return np.stack([interpolate(q,fourth_order_force(v,1/8))
                             for q,v in zip(x,(phi,phi-d),strict=True)])

        def static(t,x):
            return (1.,1.),np.zeros_like(x)

        states = []
        for n in (1,2,4):
            x = np.array([[[.28,.35,.41]],[[.71,.66,.59]]])
            p = np.array([[[.11,.02,.03]],[[-.03,-.06,.01]]])
            h = .05/n
            for i in range(n):
                x,p = advance(x,p,i*h,h,gravity,static)
            states.append(np.stack([x,p]))
        self.assertEqual(next(calls),14)
        change = np.linalg.norm(np.diff(states,axis=0).reshape(2,2,2,-1),axis=-1)
        self.assertTrue(np.all(change[1]>1.e-11))
        def reference(t,x):
            a,b = [deposit(q,np.array([.01]),8) for q in x]
            fields = solve(a,b,1/8,.01,tol=1.e-11)
            return np.stack([interpolate(x[0],fields.ordinary),interpolate(x[1],fields.twin)])

        x = np.array([[[.28,.35,.41]],[[.71,.66,.59]]])
        p = np.array([[[.11,.02,.03]],[[-.03,-.06,.01]]])
        for i in range(4):
            x,p = advance(x,p,i*h,h,reference,static)
        np.testing.assert_allclose(states[-1],np.stack([x,p]),rtol=0,atol=1.e-10)
        np.testing.assert_allclose(change[0]/change[1],4.,rtol=.08)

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
        digest = hashlib.sha256(source).hexdigest()
        current = "3834606a6859b721fc42972075de8809503ccb263ede6e792da1cb380a0f5aec"
        self.assertIn(digest, (current,"fc7f5306505d55b6eceb1bcbed4d206b611d751374f9ebd95ba7d8cb7795f64c"))
        history = types.ModuleType("lagcamb_flux")
        exec(compile(source,str(path),"exec"),history.__dict__)
        if digest == current:
            self.common_counts(history)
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

    def common_counts(self, history):
        # Kinematic fixture, not an on-shell perturbation or a cosmological transfer.
        mp = history.mp
        state = mp.zeros(12,1)
        state[0],state[2],state[3],state[5] = 2,1,-1,7
        zero = mp.zeros(1,1)
        rows = history.ordinary_volume_rows(state,mp.matrix([1]),zero,zero,5)
        shape = np.cos(2*np.pi*(np.arange(8)+.5)/8)
        def cube(amplitude):
            return np.broadcast_to((1+.001*float(amplitude)*shape)[:,None,None],(8,)*3)
        ordinary = cube(rows["ordinary_count"][0])
        twin = cube(rows["twin_count"][0])
        phi,d = self.kernel("shared",ordinary,twin,1.)
        np.testing.assert_array_equal(d,0.)
        self.assertGreater(np.ptp(phi),0.)
        # Naively depositing proper contrasts creates an artificial difference.
        wrong = cube(state[5]-2*state[2]-state[3])
        np.testing.assert_allclose((ordinary-wrong)[:,0,0],
                                   .001*float(rows["proper_minus_count_difference"][0])*shape,atol=3e-16,rtol=0)
        _,spurious = self.kernel("proper",ordinary,wrong,1.)
        self.assertGreater(np.ptp(spurious),0.)
        _,swapped = self.kernel("swapped",wrong,ordinary,1.)
        np.testing.assert_allclose(swapped,-spurious,atol=1e-11,rtol=1e-8)
