"""Run the native level dispatch with mock cells and a nonuniform FRW table."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

SOURCE = Path(__file__).resolve().parents[1]/"patch/cuRamses/cooling_fine.kjhan.f90"
MODULES = """
module amr_parameters
 integer,parameter::dp=8,ndim=3,nvector=1
end module
module amr_commons
 use amr_parameters
 type mesh
    integer::ngrid=1,igrid(1)=1
 end type
 type(mesh)::active(2)
 integer::myid=1,numbtot(1,2)=1,nstep_coarse=0,levelmin=1,n_frw=3
 real(dp)::aexp,t,dtnew(2)
 real(dp),allocatable::tau_frw(:),aexp_frw(:)
 logical::verbose=.false.,cosmo=.true.
end module
module hydro_commons
 logical::cooling=.true.,neq_chem=.false.,isothermal=.false.,delayed_cooling=.false.
end module
module cooling_module
 character(8)::cooling_method='original'
end module
module dust_mass_physics
 logical::dust_mass_enabled=.false.
contains
 logical function dust_chimes_enabled()
 dust_chimes_enabled=.false.
 end function
end module
module eunha_cooling_mod
contains
 subroutine eunha_report(i)
 integer i
 end subroutine
 subroutine eunha_interp_redshift(x)
 real(8) x
 end subroutine
end module
subroutine units(l,s,d,v,h,temp)
 use amr_commons
 real(8) l,s,d,v,h,temp
 l=1; d=1; v=1; s=10*aexp**2
end subroutine
subroutine set_table(x)
 real(8) x
end subroutine
"""
DRIVER = """
program check
 use amr_commons
 use hydro_commons
 character(16) mode
 call get_command_argument(1,mode)
 allocate(tau_frw(0:3),aexp_frw(0:3))
 tau_frw=[0d0,-1d0,-3d0,-4d0]
 aexp_frw=[1d0,.8d0,.4d0,.1d0]
 if(mode=='outside')dtnew(1)=5
 if(mode=='static')cosmo=.false.
 if(mode=='delayed')delayed_cooling=.true.
 t=-3d0; aexp=.4d0; dtnew(2)=.5d0
 call cooling_fine(2)
 t=-1.5d0; aexp=.7d0; dtnew(2)=1.5d0
 call cooling_fine(2)
 t=-.5d0; aexp=.9d0; dtnew(2)=1d0
 call cooling_fine(2)
 if(mode/='outside')dtnew(1)=3d0
 call cooling_fine(1)
end program
"""


class Clock(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name)/"clock"
        text = SOURCE.read_text()
        # Keep the dispatch, threaded argument passing and actual dtcool selection.
        dispatch = text[text.index("subroutine cooling_fine("):text.index("subroutine coolfine1(")]
        args = text[text.index("subroutine coolfine1("):].splitlines()[0]
        choice = text[text.index("     dtcool = dtnew"):text.index("     ! grackle tabular cooling")]
        integral = text[text.index("subroutine rar_integrate_clock("):]
        code = MODULES + dispatch + args + """
 use amr_commons
 integer ind_grid(1),ngrid,ilevel
 logical measure_thermal
 integer(8) thermal_cells(4)
 real(dp) thermal_energy(3),proper_seconds,dtcool,scale_t
 scale_t=10*aexp**2
""" + choice + """
 print *, 'SECONDS',dtcool
end subroutine
""" + integral + DRIVER
        Path(tmp.name,"clock.F90").write_text(code)
        subprocess.run(["gfortran","-DWITHOUTMPI","-ffree-line-length-none","-fopenmp","-fcheck=all",
                        "clock.F90","-o","clock"],cwd=tmp.name,check=True)

    def run_case(self, switch=None, mode="normal"):
        env = dict(os.environ, OMP_NUM_THREADS="2", RAR_COOLING_LEVEL_SUMMARY="1")
        env.pop("RAR_COOLING_FRW_INTEGRAL",None)
        if switch is not None:
            env["RAR_COOLING_FRW_INTEGRAL"] = switch
        return subprocess.run([self.exe,mode],env=env,capture_output=True,text=True,cwd=self.exe.parent)

    def test_partition(self):
        for switch in (None,"0","1"):
            run = self.run_case(switch)
            self.assertEqual(run.returncode,0,run.stderr)
            values = [float(x.split()[1]) for x in run.stdout.splitlines() if x.strip().startswith("SECONDS")]
            self.assertEqual(len(values),4)
            if switch=="1":
                self.assertEqual(run.stdout.count("[RAR_FRW_CLOCK]"),4)
                self.assertAlmostEqual(sum(values[:3]),values[3],places=13)
                # Independent Simpson rule across the break at tau=-3.
                expected = 10*(.5*(.25**2+4*.325**2+.4**2)+2.5*(.4**2+4*.65**2+.9**2))/6
                self.assertAlmostEqual(values[3],expected,places=13)
            else:
                self.assertNotIn("[RAR_FRW_CLOCK]",run.stdout)
                for value, target in zip(values,[.8,7.35,8.1,24.3]):
                    self.assertAlmostEqual(value,target)

    def test_reject(self):
        for switch, mode in [("bad","normal"),("1","static"),("1","outside"),("1","delayed")]:
            with self.subTest(mode=mode):
                self.assertNotEqual(self.run_case(switch,mode).returncode,0)
