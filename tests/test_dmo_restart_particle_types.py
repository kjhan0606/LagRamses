"""Exercise the actual binary-restart type reconstruction with tp absent."""
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


class LegacyParticleTypes(unittest.TestCase):
    def test_unallocated_birth_times_and_stellar_classification(self):
        source = (Path(__file__).resolve().parents[1]/
                  'patch/lagRamses/init_part.f90').read_text()
        block = re.search(r'^     if\(\.not\.has_ptype_record\)then\n'
                          r'        ! Legacy files.*?(?=^     close\(ilun\))',
                          source, re.M | re.S).group(0)
        driver = '''program regression
          implicit none
          integer, parameter :: i8b=selected_int_kind(18)
          integer, parameter :: PTYPE_DM=0,PTYPE_STAR=1,PTYPE_SINK=2
          integer :: npart2=16,i,j
          integer(i8b) :: idp(16)
          integer(kind=1) :: ptypep(16),expected(16)
          real(kind=8),allocatable :: tp(:)
          logical :: star=.false.,sink=.false.,has_ptype_record=.false.
          idp=[(int(j,i8b),j=1,16)]
          idp(1)=-1_i8b
          idp(2)=0_i8b
          expected=PTYPE_DM
          expected(1)=PTYPE_SINK
          call classify()
          if(any(ptypep/=expected)) stop 1
          ! Birth times are only allocated with stellar/sink state.
          allocate(tp(16))
          tp=0d0
          tp(2:4)=1d0
          call classify()
          if(any(ptypep/=expected)) stop 2 ! DMO flag semantics unchanged.
          star=.true.
          expected(3:4)=PTYPE_STAR
          call classify()
          if(any(ptypep/=expected)) stop 3
          star=.false.
          sink=.true.
          call classify()
          if(any(ptypep/=expected)) stop 4
          print *, 'PASS binary restart particle types'
        contains
          subroutine classify()
        '''+block+'''
          end subroutine
        end program
        '''
        compilers = [('gfortran', ['-O0', '-fcheck=all', '-ffree-line-length-none']),
                     ('ifx', ['-O3'])]
        available = [(name, flags) for name, flags in compilers if shutil.which(name)]
        if not available:
            self.skipTest('requires gfortran or ifx')
        for compiler, flags in available:
            with self.subTest(compiler=compiler), tempfile.TemporaryDirectory() as raw:
                root = Path(raw)
                (root/'test.f90').write_text(driver)
                subprocess.run([compiler, *flags, 'test.f90', '-o', 'test'],
                               cwd=root, check=True, capture_output=True, text=True)
                result = subprocess.run([str(root/'test')], cwd=root, check=True,
                                        capture_output=True, text=True)
                self.assertIn('PASS', result.stdout)


    def test_descriptor_free_record_size(self):
        source = (Path(__file__).resolve().parents[1]/
                  'patch/lagRamses/init_part.f90').read_text()
        detect = re.search(r'^subroutine detect_binary_part_ptype_record\(.*?^end subroutine [^\n]+',
                           source, re.M | re.S).group(0)
        driver = """module amr_commons
          integer, parameter :: dp=kind(1d0)
          logical :: star=.false., sink=.false., metal=.false.
        end module
        module pm_commons
          use amr_commons, only: dp
          integer :: localseed(4)=0, nsink=0
          integer(kind=8) :: nstar_tot=0
          real(dp) :: mstar_tot=0, mstar_lost=0
        end module
        program restart_layout
          use amr_commons
          use pm_commons
          implicit none
          integer :: p, flag, field, unit, status
          logical :: has_record
          integer(kind=1) :: types(3)=0
          integer(kind=8) :: ids(3)=[1,2,3]
          integer :: levels(3)=3
          real(dp) :: values(3)=1d0
          do p=3,0,-3
             do flag=0,2
                open(newunit=unit,file='part_test',status='replace',form='unformatted')
                write(unit)2
                write(unit)3
                write(unit)p
                write(unit)localseed
                write(unit)nstar_tot
                write(unit)mstar_tot
                write(unit)mstar_lost
                write(unit)nsink
                do field=1,7
                   write(unit)values(:p)
                enddo
                write(unit)ids(:p)
                write(unit)levels(:p)
                if(flag==1)write(unit)types(:p)
                write(unit)values(:p) ! particle potential
                if(flag==2)write(unit)123 ! malformed trailing record
                close(unit)
                call detect_binary_part_ptype_record('part_test',p,3,has_record,status)
                if(flag==2)then
                   if(status/=6)stop 1
                else
                   if(status/=0)stop 2
                   if(has_record.neqv.(flag==1))stop 3
                endif
             enddo
          enddo
        end program
        """ + detect + '\n'
        compilers = [('gfortran', '-cpp'), ('ifx', '-fpp')]
        available = [(compiler, preprocess) for compiler, preprocess in compilers if shutil.which(compiler)]
        if not available:
            self.skipTest('requires gfortran or ifx')
        for compiler, preprocess in available:
            with self.subTest(compiler=compiler), tempfile.TemporaryDirectory() as raw:
                root = Path(raw)
                (root/'test.f90').write_text(driver)
                subprocess.run([compiler, preprocess, '-DOUTPUT_PARTICLE_POTENTIAL', '-O0',
                                'test.f90', '-o', 'test'], cwd=root, check=True)
                subprocess.run([str(root/'test')], cwd=root, check=True)


if __name__ == '__main__':
    unittest.main()
