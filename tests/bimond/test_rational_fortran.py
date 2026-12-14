"""Small manufactured-array unit tests of the isolated native FFTW kernel."""
import os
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
    @unittest.skipUnless(shutil.which("gfortran"),"needs gfortran")
    def test_sector_potentials(self):
        prefix = Path(os.environ.get("BIMOND_FFTW_PREFIX",sys.prefix))
        if not (prefix/"include/fftw3.f03").exists():
            self.skipTest("Set BIMOND_FFTW_PREFIX to a compatible FFTW installation")
        src = Path(__file__).resolve().parents[2]/"patch/lagRamses/bimond_rational.f90"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"driver.f90").write_text(DRIVER)
            subprocess.run(["gfortran","-fcheck=all","-O1",str(src),"driver.f90",
                            f"-I{prefix}/include",f"-L{prefix}/lib",f"-Wl,-rpath,{prefix}/lib","-lfftw3","-o","driver"],
                           cwd=root,check=True)
            a,b,_,_,_ = fixture(8)
            for i,(u,v,a0) in enumerate(((a,b,.25),(b,a,.25),(a,a,.25),(a,b,200.))):
                case = root/str(i)
                case.mkdir()
                with (case/"source").open("xb") as stream:
                    for x in (u,v):
                        x.ravel(order="F").tofile(stream)
                    np.array([a0]).tofile(stream)
                result = subprocess.run([root/"driver"],cwd=case,check=True,capture_output=True,text=True)
                status,count,err = result.stdout.split()
                self.assertEqual(int(status),0)
                self.assertEqual(int(count)==0,u is v)
                self.assertLessEqual(float(err),1.e-9)
                phi,d = np.fromfile(case/"fields").reshape((8,8,8,2),order="F").transpose(3,0,1,2)
                ref = solve(u,v,1/8,a0)
                np.testing.assert_allclose(d,ref.difference_potential,atol=1.e-10,rtol=1.e-8)
                from rational_reference import fourth_order_force
                for field,expected in ((phi,ref.ordinary),(phi-d,ref.twin)):
                    np.testing.assert_allclose(fourth_order_force(field,1/8),expected,atol=1.e-9,rtol=1.e-8)
