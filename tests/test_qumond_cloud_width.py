"""Exercise the production octree overlap routine on a synthetic 2/3 mesh."""
from pathlib import Path
import subprocess
import tempfile
import unittest

SRC = Path(__file__).resolve().parents[1]/"patch/lagRamses"

STUBS = """
module amr_parameters
 integer,parameter :: twotondim=8,amr_block_size=1
end module
module amr_commons
 integer,parameter :: dp=kind(1d0),ncoarse=1,nlevelmax=3
 integer :: son(81)=0
 real(dp) :: xg(10,3)
end module
module qumond_composite
 use amr_commons
 type composite_mesh_t
    integer :: n=71,cell(71)
    real(dp) :: box=1d0,width(71)
 end type
end module
subroutine clean_stop
 error stop 42
end subroutine
"""

DRIVER = """
program cloud
 use amr_commons
 use qumond_composite
 use qumond_composite_clouds
 implicit none
 type(composite_mesh_t) :: mesh
 integer,allocatable :: ptr(:),leaf(:)
 real(dp),allocatable :: weights(:)
 real(dp) :: pos(1,3),err,width
 integer :: i,d
 character(20) :: mode
 call get_command_argument(1,mode)
 ! Root cells 2:9, level two 10:73, refine only cell 10 into 74:81.
 son(1)=1
 xg(1,:)=0.5d0
 do i=2,9
    son(i)=i
    do d=1,3
       xg(i,d)=0.25d0+0.5d0*ibits(i-2,d-1,1)
    enddo
 enddo
 son(10)=10
 xg(10,:)=0.125d0
 mesh%cell=[(i,i=11,81)]
 mesh%width(:63)=0.25d0
 mesh%width(64:)=0.125d0
 pos=0.125d0
 width=0.125d0
 call native_cloud_map(mesh,pos,width,ptr,leaf,weights,err)
 if(size(weights)/=8.or.any(leaf<64).or.any(weights/=0.125d0))error stop 1
 select case(mode)
 case('touch')
    pos(1,1)=0.1875d0
 case('drift')
    pos(1,1)=0.1876d0
 case('wrap')
    pos(1,1)=0.0624d0
 case('base')
    width=0.25d0
    pos(1,1)=0.25d0
 end select
 call native_cloud_map(mesh,pos,width,ptr,leaf,weights,err)
 if(abs(sum(weights)-1d0)>1d-14.or.err>1d-14)error stop 2
 if(mode=='touch'.and.(size(weights)/=4.or.any(weights/=0.25d0)))error stop 3
 if(mode=='base'.and.abs(sum(weights,mask=leaf<64)-0.5d0)>1d-14)error stop 4
end program
"""


class CloudWidthTest(unittest.TestCase):
    def test_support(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path/"stubs.f90").write_text(STUBS)
            (path/"driver.f90").write_text(DRIVER)
            subprocess.run(["gfortran","-cpp","-ffree-line-length-none","-fcheck=all",
                            "stubs.f90",str(SRC/"qumond_composite_clouds.f90"),
                            "driver.f90","-o","cloud"],cwd=tmp,check=True)
            for mode in ("touch","base","drift","wrap"):
                with self.subTest(mode=mode):
                    run = subprocess.run(["./cloud",mode],cwd=tmp,capture_output=True,text=True)
                    if mode in ("drift","wrap"):
                        self.assertNotEqual(run.returncode,0)
                        self.assertIn("leaf wider than its fixed width",run.stdout)
                    else:
                        self.assertEqual(run.returncode,0,run.stdout+run.stderr)
