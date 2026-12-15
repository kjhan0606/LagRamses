import subprocess
import tempfile
from pathlib import Path
import unittest
from lcdm_g434_phase_check import signatures, compare, verify_patch

HERE = Path(__file__).resolve().parent
SOURCE = "9caad93707e30ecb12ce3e29449a0a46832f3b20"


class Phase(unittest.TestCase):
    def test_compiled(self):
        name = "patch/lagRamses/init_part.f90"
        patch = HERE/"g434_phase.patch"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            file = root/name
            file.parent.mkdir(parents=True)
            file.write_bytes(subprocess.check_output(["git","show",SOURCE+":"+name],cwd=HERE))
            subprocess.run(["git","apply",str(patch)],cwd=root,check=True)
            verify_patch(root,patch)
            text = file.read_text()
            sub = text[text.index("subroutine rar_g434_phase(stage)"):].split("end subroutine rar_g434_phase")[0]
            driver = """
module amr_commons
 integer :: myid=1
end module
module pm_commons
 real(8) :: xp(2,3),vp(2,3),mp(2)
 integer :: npart=2
end module
program test
 use amr_commons
 use pm_commons
 xp=.25d0
 xp(2,1)=.875d0
 vp=-1.d-5
 vp(2,2)=1.d-5
 mp=[1.d-11,8.d-11]
 call rar_g434_phase('loaded')
 xp=xp(2:1:-1,:)
 vp=vp(2:1:-1,:)
 mp=mp(2:1:-1)
 call rar_g434_phase('exchanged')
 vp=vp(2:1:-1,:)
 call rar_g434_phase('exchanged')
 vp=vp(2:1:-1,:)
 xp(1,1)=nearest(xp(1,1),-1.d0)
 call rar_g434_phase('exchanged')
 xp(1,1)=1.d0
 call rar_g434_phase('exchanged')
end program
"""
            (root/"check.f90").write_text(driver+sub+"end subroutine rar_g434_phase\n")
            subprocess.run(["gfortran","-fcheck=all","-ftrapv","check.f90","-o","check"],cwd=root,check=True)
            rows = subprocess.check_output(["./check"],cwd=root,text=True).splitlines()
            self.assertEqual(len(rows),5)
            self.assertEqual(signatures("\n".join(rows[:2]),{1:2})[0],2)
            for row in rows[2:]:
                with self.assertRaises(ValueError):
                    signatures(rows[0]+"\n"+row,{1:2})

    def test_rank_transfer(self):
        log = """RAR_G434_PHASE_V1 loaded 1 2 0 100 200
RAR_G434_PHASE_V1 exchanged 2 1 0 80 130
RAR_G434_PHASE_V1 loaded 2 0 0 0 0
RAR_G434_PHASE_V1 exchanged 1 1 0 20 70"""
        a = signatures(log,{1:1,2:1})
        self.assertEqual(a,[2,100,200])
        with self.assertRaises(ValueError):
            compare(a,[2,101,200])
        for bad in (log+"\n"+log,log.split("\n",1)[1],log.replace("80 130","80 131")):
            with self.assertRaises(ValueError):
                signatures(bad,{1:1,2:1})
