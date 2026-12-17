#!/usr/bin/env python3
"""Generate a fixture-only restart experiment; never alter production sources."""
from pathlib import Path
import sys
p=Path(sys.argv[1]);p.mkdir(parents=True,exist_ok=True)
def replace_once(s,a,b):
    if s.count(a)!=1: raise ValueError('Unexpected source: '+a)
    return s.replace(a,b,1)
a=Path(sys.argv[2]).read_text()
a=replace_once(a,'if(use_fdm.or.use_neutrino.or.sidm.or.use_mond.or.nrestart/=0)return',
                 'if(use_fdm.or.use_neutrino.or.sidm.or.use_mond)return ! TEST-ONLY')
(p/'amr_parameters.jaehyun.f90').write_text(a)
t=Path(sys.argv[3]).read_text()
t=replace_once(t,'qh_checkpoint_proper_time,qumond_history_abort',
                 'qh_checkpoint_proper_time,qumond_history_abort,qh_evolve')
t=replace_once(t,'  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite\n  use amr_commons\n',
                 '  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite\n  use cosmic_ray_physics, only: cr_enabled\n  use amr_commons\n')
t=replace_once(t,'  call qumond_prepare_empty_pic()\n', '''  call qumond_prepare_empty_pic()
  ! TEST-ONLY: admitted exclusively for the fixed, single-rank GRAFIC fixture.
  if(nrestart>0.and.rar_adaptive_birth)then
     if(ncpu/=1.or.use_mond.or.qh_evolve.or.cr_enabled.or.levelmin/=3.or. &
          nlevelmax/=10.or.rar_birth_level/=4.or.count(initfile/=' ')/=2)then
        write(*,*) 'ERROR: RAR_POPIII_RESTART_TEST fixture mismatch'
        call MPI_ABORT(MPI_COMM_WORLD,91,info_diag)
     endif
     nlevelmax_part=4
     if(myid==1)write(*,*) 'RAR_POPIII_RESTART_TEST_ONLY initial_particle_level=',nlevelmax_part
  endif
''')
(p/'init_time.kjhan.f90').write_text(t)
s=Path(sys.argv[4]).read_text()
s=replace_once(s,'''if(enable_snii.and.all(active_element).and.nrestart==0.and..not.cr_enabled.and. &
            (rar_adaptive_birth.or.(qh_evolve.and.qh_stellar_pic.and.qh_stellar_sources.and. &
             (ic_refmap_fixed.neqv.qh_regrid).and.(sink.eqv.qh_sink_sources).and.ncpu==1))) &''',
'''if(enable_snii.and.all(active_element).and..not.cr_enabled.and. &
            ((rar_adaptive_birth.and..not.use_mond.and..not.qh_evolve.and.ncpu==1).or. &
             (nrestart==0.and.qh_evolve.and.qh_stellar_pic.and.qh_stellar_sources.and. &
              (ic_refmap_fixed.neqv.qh_regrid).and.(sink.eqv.qh_sink_sources).and.ncpu==1))) &''')
(p/'stellar_ramses_runtime.f90').write_text(s)
