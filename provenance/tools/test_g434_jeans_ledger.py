"""Run the CPU post-sink operation on one synthetic oct with counterposed orbital velocities."""
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
COOL = Path("patch/cuRamses/cooling_fine.kjhan.f90")
MODULES = """
module amr_parameters
 integer,parameter::twotondim=8,amr_block_size=1
end module
module amr_commons
 implicit none
 integer,parameter::dp=kind(1.d0),nvector=8,ndim=3,ncoarse=0
 integer::levelmin=1,nlevelmax=1,myid=1,nstep_coarse=600,icoarse_min=0,icoarse_max=0
 integer::son(8)=0
 real(dp)::boxlen=1,aexp=.25d0
 type level
    integer::ngrid=1,igrid(1)=1
 end type
 type(level)::active(1)
end module
module hydro_commons
 implicit none
 real(8)::uold(8,18),gamma=5.d0/3,smallr=1.d-12,smallc=1.d-10
 real(8)::eeos_poly_coeff=1,eeos_poly_alpha=2
contains
 real(8) function magnetic_energy(row)
 real(8)::row(:)
 magnetic_energy=0
 end function
end module
"""
DRIVER = """
program check
 use amr_commons
 use hydro_commons
 implicit none
 uold=0
 uold(:,1)=1
 uold(:,5)=2.5d0
 ! Two opposite sides of a ring at x=-R,+R.
 uold(1:2,3)=[-2.d0,2.d0]
 uold(3,2)=.5d0
 uold(3,5)=.25d0
 uold(4,4)=200
 uold(4,5)=20001
 son(5)=1
 uold(5,5)=.25d0
 call enforce_eeos_after_sink
 write(*,'(A,8(1X,ES25.16E3))') 'RESULT',uold(1:2,3),uold(3,2),uold(4,4),uold(1,5),uold(3:5,5)
end program
"""


class Ledger(unittest.TestCase):
    def test_counterposed_orbits(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder/COOL).parent.mkdir(parents=True)
            shutil.copy(ROOT/COOL,folder/COOL)
            def compile_fixture():
                text=(folder/COOL).read_text()
                start="subroutine enforce_eeos_after_sink"
                sub=text[text.index(start):text.index("end "+start)]+"end "+start
                (folder/"check.F90").write_text(MODULES+sub+"\n"+DRIVER)
                subprocess.run(["gfortran","-std=f2008","-ffree-line-length-none","-DNENER=0",
                                "-fcheck=all","-I"+str(ROOT/"patch/lagRamses"),"check.F90","-o","check"],
                               check=True,cwd=tmp)

            def run(flag):
                return subprocess.check_output(["./check"],env={**os.environ,"RAR_JEANS_LEDGER":flag},
                                               cwd=tmp,text=True).splitlines()

            compile_fixture()
            original, = run("0")
            cap=100*math.sqrt(10/9)
            for actual,expected in zip(map(float,original.split()[1:]),
                                       [-math.sqrt(3),math.sqrt(3),0,cap,2.5,1,20001,.25]):
                self.assertAlmostEqual(actual,expected)
            for patch in ("ledger","proper","thermal"):
                subprocess.run(["git","apply",str(ROOT/f"provenance/tools/g434_jeans_{patch}.patch")],
                               cwd=tmp,check=True)
                compile_fixture()
                if patch=="thermal":
                    line,result = run("1")
                    self.assertEqual([result],run("0"))
                    self.assertEqual(len(result.split()),9)
                    self.assertEqual(len(line.split()),12)
                    for measured,target in zip(map(float,result.split()[1:]),
                            [-2.,2.,.5,cap,3.,1.125,20001.,.25]):
                        self.assertAlmostEqual(measured,target)
                    self.assertEqual(line.split()[4:6],["3","1"])
                    for measured,target in zip(map(float,line.split()[6:]),
                            [.25,0,1.875/8,0,(200-cap)/8,(20000-cap**2/2)/8]):
                        self.assertAlmostEqual(measured,target,places=10)
                    continue
                self.assertEqual(run("0"),[original])
                line, result = run("1")
                self.assertEqual(original,result)
                tokens=line.split()
                self.assertEqual(tokens[:6],["RAR_JEANS_V1","1","600","1","3","1"])
                expected=[.25,(4-2*math.sqrt(3)+.5)/8,.75/8,1.125/8,(200-cap)/8,(20000-cap**2/2)/8]
                self.assertEqual(len(tokens),12)
                for measured,target in zip(map(float,tokens[6:]),expected):
                    self.assertAlmostEqual(measured,target,places=10)
