"""Galilean boost control for a rotating pair in the CPU pressure operation."""
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from test_g434_jeans_ledger import MODULES, ROOT, COOL

DRIVER = """
program boost
 use amr_commons
 use hydro_commons
 implicit none
 integer :: i
 real(dp) :: v(2),e0
 do i=-3,3
    ! Unit-density pair at opposite x, identical internal energies.
    v=[-2.d0,2.d0]+real(i,dp)
    uold=0
    uold(:,1)=1
    uold(:,5)=2
    uold(1:2,3)=v
    uold(1:2,5)=.5d0+.5d0*v**2
    e0=sum(uold(1:2,5))
    call enforce_eeos_after_sink
    write(*,'(A,I4,5(1X,ES25.16E3))') 'PAIR',i,uold(1:2,3),sum(uold(1:2,5))-e0, &
         uold(1:2,5)-.5d0*uold(1:2,3)**2
 end do
end program
"""


def fixture(patches,driver=DRIVER):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/COOL).parent.mkdir(parents=True)
        shutil.copy(ROOT/COOL,folder/COOL)
        for patch in patches:
            subprocess.run(["git","apply",str(ROOT/f"provenance/tools/g434_jeans_{patch}.patch")],
                           cwd=tmp,check=True)
        text = (folder/COOL).read_text()
        start = "subroutine enforce_eeos_after_sink"
        sub = text[text.index(start):text.index("end "+start)]+"end "+start
        (folder/"boost.F90").write_text(MODULES+sub+"\n"+driver)
        subprocess.run(["gfortran","-std=f2008","-ffree-line-length-none","-DNENER=0",
                        "-fcheck=all","-I"+str(ROOT/"patch/lagRamses"),"boost.F90","-o","boost"],
                       cwd=tmp,check=True)
        lines = subprocess.check_output(["./boost"],cwd=tmp,text=True,
                    env={**os.environ,"RAR_JEANS_LEDGER":"1"}).splitlines()
        return [line.split() for line in lines]


class Boost(unittest.TestCase):
    def check_variant(self,patches,preserve):
        rows = fixture(patches)
        self.assertEqual(len(rows),14)
        for j in range(7):
            ledger,pair = rows[2*j:2*j+2]
            self.assertEqual(ledger[:6],["RAR_JEANS_V1","1","600","1","2","0"])
            self.assertEqual(pair[0],"PAIR")
            boost = int(pair[1])
            self.assertEqual(boost,j-3)
            left,right,added,t1,t2 = map(float,pair[2:])
            for t in (t1,t2):
                self.assertAlmostEqual(t,1.)
            before = [boost-2,boost+2]
            expected = before if preserve else [
                math.copysign(math.sqrt(max(0,v*v-1)),v) for v in before]
            for actual,target in zip([left,right],expected):
                self.assertAlmostEqual(actual,target)
            self.assertAlmostEqual(float(ledger[8]),added/8)
            self.assertAlmostEqual(float(ledger[9]),(1.-added)/8)
            self.assertAlmostEqual(float(ledger[7]),(sum(map(abs,before))-abs(left)-abs(right))/8)
            retention = (right-left)/4.
            if preserve:
                self.assertAlmostEqual(retention,1.)
                self.assertAlmostEqual(added,1.)
            else:
                ratios = (math.sqrt(3)/2, math.sqrt(2)/2, math.sqrt(15)/4, math.sqrt(24)/4)
                self.assertAlmostEqual(retention,ratios[abs(boost)])
                if abs(boost)==3:
                    self.assertGreater(retention,1.)
                    self.assertGreater(float(ledger[7]),0.)

    def test_original_and_proper(self):
        for patches in (["ledger"],["ledger","proper"]):
            self.check_variant(patches,False)

    def test_thermal_source(self):
        self.check_variant(["ledger","proper","thermal"],True)
