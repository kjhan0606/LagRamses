! Diagnostic link only. Restore the accumulation before its first sample.
subroutine resume_expansion() bind(C,name="__wrap_collect_expansion_")
  use expansion_mask,only:nstep_coarse,ncenter,sample_step,myid,ncpu
  use poisson_commons,only:qh_checkpoint_restored,qh_checkpoint_step,qh_checkpoint_previous
  implicit none
  interface
     subroutine original() bind(C,name="__real_collect_expansion_")
     end subroutine
  end interface
  if(ncpu/=16.or.nstep_coarse<280.or.nstep_coarse>283)error stop 191
  if(sample_step==-1)then
     if(.not.qh_checkpoint_restored.or.qh_checkpoint_step/=280.or. &
          qh_checkpoint_previous/=279.or.nstep_coarse/=280)error stop 192
     call restore_expansion('centres.txt',nstep_coarse)
     if(ncenter/=18)error stop 193
     write(*,'(A,3(1x,I0))')'G434_RESTORE_V1',nstep_coarse,myid,ncenter
  else
     if(sample_step/=nstep_coarse-1)error stop 194
  endif
  call original()
end subroutine
