"""Compare the release model with the unmodified Fortran predicate on synthetic inputs."""
from pathlib import Path
import subprocess
import tempfile
import unittest

from lcdm_g434_holdback import ordinary_ceiling, release_scale_factor

SOURCE = "9caad93707e30ecb12ce3e29449a0a46832f3b20"


class CoolingHoldback(unittest.TestCase):
    def test_schedule(self):
        for cap in (17,18):
            self.assertEqual(ordinary_ceiling(.01,cap),13)
            self.assertEqual(ordinary_ceiling(1.,cap),cap)
            self.assertEqual(ordinary_ceiling(.01,cap,cooling=False),cap)
            self.assertEqual(ordinary_ceiling(.01,cap,holdback=False),cap)
            self.assertEqual(ordinary_ceiling(.01,cap,collapse=2),15)
            for child in range(14,cap+1):
                a = release_scale_factor(child,cap)
                self.assertEqual(ordinary_ceiling(a,cap),child)
                self.assertEqual(ordinary_ceiling(a*(1.-1.e-8),cap),child-1)
        self.assertEqual(ordinary_ceiling(.5,17),16)
        self.assertEqual(ordinary_ceiling(.5,18),17)
        for a in (0.,-1.,float("nan")):
            with self.assertRaises(ValueError):
                ordinary_ceiling(a,17)

    def test_pinned_fortran(self):
        code = subprocess.check_output(
            ["git","show",SOURCE+":patch/lagRamses/flag_utils.kjhan.f90"],
            cwd=Path(__file__).resolve().parent,text=True)
        start = code.index("prevent_refine=.false.",code.index("! Do we prevent the whole level"))
        end = code.index("! The void floor",start)
        driver = """program gates
implicit none
integer, parameter :: ndim=3, nlevelmax_part=12
logical :: prevent_refine, cooling, q_refine_holdback, cosmo=.true.
integer :: ilevel,nlevelmax,nlevel_collapse,ios
real(8) :: dx_loc,dx_min,scale=1.d0,aexp
do
 read(*,*,iostat=ios) ilevel,nlevelmax,nlevel_collapse,cooling,q_refine_holdback,aexp
 if(ios/=0)exit
 dx_loc=(0.5d0**ilevel)*scale
""" + code[start:end] + """
 write(*,'(L1)') prevent_refine
end do
end program
"""
        inputs, expected = [], []
        for cap in (17,18):
            for parent in range(12,cap):
                edge = 4.**(1./3.)*2.**(parent-cap)
                for collapse in (0,1):
                    for cool,gate in ((True,True),(False,True),(True,False)):
                        limit = release_scale_factor(parent+1,cap,collapse=collapse,
                                                     cooling=cool,holdback=gate)
                        for a in (.01,edge*.999999,edge*1.000001,1.):
                            inputs.append(f"{parent} {cap} {collapse} {cool} {gate} {a}\n")
                            expected.append("T" if a < limit else "F")
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp,"driver.f90").write_text(driver)
            subprocess.run(["gfortran","-fcheck=all","driver.f90","-o","gate"],cwd=tmp,check=True)
            actual = subprocess.check_output(["./gate"],cwd=tmp,text=True,input="".join(inputs))
        self.assertEqual(actual.split(),expected)
