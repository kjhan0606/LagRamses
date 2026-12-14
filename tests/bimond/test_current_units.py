"""Exercise the actual units routine and isolated particle drift statement on synthetic inputs."""
from pathlib import Path
import hashlib
import os
import subprocess
import tempfile
import types
import unittest

import numpy as np

from current_units import C_KMS, CurrentUnits

SRC = Path(__file__).resolve().parents[2]/"patch/cuRamses"
DRIVER = """
module amr_commons
implicit none
integer,parameter :: dp=kind(1d0)
real(dp) :: aexp,h0,boxlen_ini,units_density=1,units_time,units_length,omega_m=.3d0,rhoc=1
logical :: cosmo
end module
module hydro_commons
end module
module cooling_module
real(8),parameter :: kB=1d0,mH=1d0,X=.76d0
end module
program fixture
use amr_commons
implicit none
integer :: ind_part(2)=[1,2],j,idim,ilevel
real(dp) :: l,t,d,v,h,temp,xp(2,1),new_xp(2,1),new_vp(2,1),dtnew(1)
read(*,*) cosmo,aexp,h0,boxlen_ini,units_length,units_time
call units(l,t,d,v,h,temp)
print *,l,t,v
read(*,*) xp,new_vp,dtnew
ilevel=1
idim=1
do j=1,2
@DRIFT@
end do
print *,new_xp
end program
"""


class UnitsTest(unittest.TestCase):
    def test_period_and_domain(self):
        u = CurrentUnits(1.,1.,C_KMS*1.e5,1.)
        for cycles in (0.,-.5,.5,1.1,8.,9.):
            with self.assertRaises(ValueError):
                u.mode({},2*np.pi*cycles,16)
        with self.assertRaises(ValueError):
            CurrentUnits(1.,0.,1.,1.)

    @unittest.skipUnless(os.environ.get("BIMOND_LAGCAMB"),"set BIMOND_LAGCAMB for coupled rows")
    def test_common_drift(self):
        path = Path(os.environ["BIMOND_LAGCAMB"])/"camb/bimond_history.py"
        source = path.read_bytes()
        if hashlib.sha256(source).hexdigest()=="fc7f5306505d55b6eceb1bcbed4d206b611d751374f9ebd95ba7d8cb7795f64c":
            self.skipTest("Historical flux-only revision lacks the coupled chart")
        self.assertEqual(hashlib.sha256(source).hexdigest(),
                         "3834606a6859b721fc42972075de8809503ccb263ede6e792da1cb380a0f5aec")
        history = types.ModuleType("history")
        exec(compile(source,str(path),"exec"),history.__dict__)
        mp = history.mp
        drift, = [line for line in (SRC/"move_fine.kjhan.f90").read_text().splitlines()
                  if line.strip().startswith("new_xp(j,idim)=xp(ind_part(j),idim)+new_vp")]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"probe.f90").write_text(DRIVER.replace("@DRIFT@",drift))
            subprocess.run(["gfortran","-fcheck=all","probe.f90",SRC/"units.f90","-o","probe"],
                           cwd=root,check=True)
            for cosmo,a in ((False,1.),(True,.25),(True,.5)):
                with self.subTest(cosmo=cosmo,a=a):
                    href = 73.e5/3.08e24
                    length = a*25/.68*3.08e24 if cosmo else 3.0856775814913673e22
                    time = a*a*3.08e24/68.e5 if cosmo else 3.8707679655184575e15
                    u = CurrentUnits(a,href,length,time)
                    k = 6*np.pi/u.box_z
                    state = mp.zeros(12,1)
                    state[0],state[5],state[6] = .001,.002,k*1.e-5
                    rows = history.ordinary_volume_rows(state,mp.matrix([.001]),mp.matrix([-2.e-5]),
                                                        mp.matrix([-5.e-5]),k)
                    mode = u.mode({key:list(row) for key,row in rows.items()},k,16)
                    self.assertEqual(mode["cycles"],3)
                    # At a sine maximum the mode amplitudes equal the particle offsets and velocities.
                    x = 1/12 + mode["displacement"][:,0]
                    dt = .001
                    args = f"{'T' if cosmo else 'F'} {a} 68 25 3.0856775814913673e22 3.8707679655184575e15\n"
                    args += " ".join(map(str,[*x,*mode["drift"][:,0],dt]))+"\n"
                    output = subprocess.check_output(["./probe"],input=args,text=True,cwd=root)
                    l,t,v,*end = np.fromstring(output,sep=" ")
                    np.testing.assert_allclose([l,t,v/1.e5],[length,time,u.velocity_kms],rtol=2e-15)
                    expected = np.array([1.e-5,-2.e-5])
                    np.testing.assert_allclose((end-x)*v/1.e5/dt,a*C_KMS*expected,rtol=1e-9)
                    np.testing.assert_allclose(-6*np.pi*(end-x)/(dt*t*href),-k*expected,rtol=1e-9)
                    np.testing.assert_allclose(-6*np.pi*(x-1/12),[.001,-.001],atol=1.e-15)

                    # A centre-loaded lattice with subcell sine displacements has
                    # a centred-difference response in the odd Fourier harmonic.
                    from verify_bimond_two_sector import deposit
                    n = 16
                    grid = (np.indices((n,)*3).reshape(3,-1).T+.5)/n
                    phase = 6*np.pi*grid[:,0]
                    window = np.sinc(6/n)
                    for sector in range(2):
                        def harmonic(offset):
                            particle = grid.copy()
                            particle[:,0] += offset*np.sin(phase)
                            rho = deposit(particle,np.full(n**3,1./n**3),n)
                            self.assertAlmostEqual(rho.mean(),1.)
                            return 2*np.mean((rho.ravel()-1)*np.cos(phase))
                        initial = harmonic(mode["displacement"][sector,0])
                        final = harmonic(end[sector]-1/12)
                        self.assertAlmostEqual(initial,(-1)**sector*.001*window,delta=1.e-14)
                        self.assertAlmostEqual(final-initial,window*dt*mode["count_rate"][sector,0],delta=1.e-14)


class TwinSplitTest(unittest.TestCase):
    def test_constant_metric_linear_momentum(self):
        # B=2, dtau/dt_code=1. Momentum on two columns has opposite slopes.
        u = CurrentUnits(1.,1.,2*C_KMS*1.e5,1.)
        initial = np.array([2.,-1.])
        slope = np.array([-4.,2.])
        shift = np.array([.1,.3])
        def sample(t):
            p = initial+slope*t
            x = (initial-shift)*t+slope*t*t/2
            path = dict(ordinary_factor=t,twin_factor=t,free=initial*t,driven=slope*t*t/2,
                        chart_shift=shift*t,displacement=x,common_clock_bias=np.zeros(2))
            chart = dict(ordinary_count=[0,0],ordinary_dz_dtau=[0,0],
                         twin_count=-np.pi*x,twin_dz_dtau=p-shift)
            return dict(tau=t,twin_momentum=p,ordinary_volume_chart=chart,canonical_drift=path,
                        transport=dict(volume_ordinary_count=dict(integral=[0,0]),
                                       twin_momentum=dict(integral=slope*t)))
        result = u.twin_split(sample(.25),sample(.75),np.pi,16)
        for name in ("first","second"):
            np.testing.assert_allclose(result[name],slope/4)
        np.testing.assert_allclose(result["mean_drift"],-shift/2,atol=1.e-15)
        np.testing.assert_allclose(result["half_offset_error"],0.,atol=1.e-15)


class MeshAccelerationTest(unittest.TestCase):
    def test_derivative(self):
        # B=2, a=exp(tau), dtau/dt_code=3*a^2, z'=(1+tau,2-tau).
        def state(t):
            a = np.exp(t)
            u = CurrentUnits(a,1.,2*a*C_KMS*1.e5,3*a*a)
            chart = dict(ordinary_dz_dtau=[1+t],twin_dz_dtau=[2-t],ordinary_count=[0],twin_count=[0])
            return u,chart
        u,chart = state(0)
        terms = dict(ordinary=[3],ordinary_shift=[3],twin=[3],twin_lapse=[6],twin_clock=[1],twin_shift=[-4])
        sample = dict(ordinary_volume_chart=chart,mesh_acceleration=terms)
        actual = u.mesh_acceleration(sample,np.pi,8)
        def drift(t):
            units,c = state(t)
            return units.mode(c,np.pi,8)["drift"]
        h = 1.e-5
        expected = (drift(h)-drift(-h))/(np.sinh(2*h)/3)
        np.testing.assert_allclose(actual,expected,rtol=2.e-10)
        terms["twin_clock"] = [0]
        with self.assertRaisesRegex(ValueError,"Inconsistent"):
            u.mesh_acceleration(sample,np.pi,8)
