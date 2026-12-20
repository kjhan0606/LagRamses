! No fluid evolution. The empty sample on each rank mimics zero new
! selections in the four archived updates after the virtual split.
program check_resume
  use mpi
  use expansion_mask,only:active,ncpu,myid,nstep_coarse,ncenter,sample_step,centers
  use poisson_commons,only:qh_checkpoint_restored,qh_checkpoint_step,qh_checkpoint_previous
  implicit none
  integer::rc,r,step,local(3,18),baseline(3,18)
  call MPI_Init(rc)
  call MPI_Comm_size(MPI_COMM_WORLD,ncpu,rc)
  call MPI_Comm_rank(MPI_COMM_WORLD,r,rc)
  myid=r+1
  if(ncpu/=16)error stop 195
  allocate(active(12))
  active(12)%ngrid=0
  qh_checkpoint_restored=.true.
  qh_checkpoint_step=280
  qh_checkpoint_previous=279
  do step=280,283
     nstep_coarse=step
     call collect_expansion()
     if(sample_step/=step.or.ncenter/=18)error stop 196
     if(step==280)then
        local=centers(:,1:18)
        baseline=local
        call MPI_Bcast(baseline,size(baseline),MPI_INTEGER,0,MPI_COMM_WORLD,rc)
        if(rc/=MPI_SUCCESS.or.any(local/=baseline))error stop 197
     endif
     if(any(centers(:,1:18)/=baseline))error stop 198
  enddo
  write(*,'(A,1x,I0)')'G434_RESUME_TEST_OK',myid
  call MPI_Finalize(rc)
end program
