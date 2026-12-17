#!/usr/bin/env python3
"""Modify energy diagnostic timing only for the fixed restart experiment."""
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text()
def change(a,b):
 global s
 if s.count(a)!=1:raise ValueError('Unexpected source anchor: '+a)
 s=s.replace(a,b,1)
change('  real(kind=8),save::ttstart=0\n  integer::i,itest,info',
       '  real(kind=8),save::ttstart=0\n  logical,save::rar_restart_diagnostic_pending=.true.\n  integer::i,itest,info')
change('  if(nstep_coarse .ne. nstep_coarse_old)then', '''  ! TEST ONLY: let the existing endpoint energy bookkeeping run once after
  ! fixture restart. This temporary value is consumed only by update_time;
  ! the usual assignment below resets it before returning to the caller.
  if(nrestart>0.and.rar_adaptive_birth.and.ilevel==levelmin.and.rar_restart_diagnostic_pending)then
     if(ncpu/=1.or.use_mond.or.levelmin/=3.or.nlevelmax/=10.or.rar_birth_level/=4)then
        write(*,*) 'ERROR: energy restart test fixture mismatch'
        call MPI_ABORT(MPI_COMM_WORLD,92,info)
     endif
     nstep_coarse_old=nstep_coarse-1
     rar_restart_diagnostic_pending=.false.
     if(myid==1)write(*,*) 'RAR_RESTART_ENERGY_TEST_ONLY',nstep_coarse,nstep_coarse_old
  endif
  if(nstep_coarse .ne. nstep_coarse_old)then''')
Path(sys.argv[2]).write_text(s)
