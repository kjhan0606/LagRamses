! Exercise successful fluxes and a deliberate density-floor rejection.
program peak_face_failure_test
#ifdef PEAK_TEST_MPI
  use mpi, only: MPI_Init, MPI_Comm_rank, MPI_Barrier, MPI_Finalize, MPI_COMM_WORLD
#endif
  use iso_fortran_env, only: dp=>real64
  use peak_face_kernel, only: limit_face
  implicit none
  real(dp) :: l(18),r(18),high(18),low(18),limited(18),theta,cfl,rho
  character(12) :: mode
  integer :: rank
#ifdef PEAK_TEST_MPI
  integer :: ierr
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
#else
  rank=0
#endif
  call get_command_argument(1,mode)
  high=0._dp
  l=0._dp
  l(1)=1._dp
  l(2)=0.3_dp
  l(5)=1._dp
  l(6:18)=0.01_dp
  r=l
  if(mode=='reject')then
#ifdef PEAK_TEST_MPI
     if(rank/=0)then
        call MPI_Barrier(MPI_COMM_WORLD,ierr)
        error stop 'rank passed the failed face'
     endif
#endif
     ! Expansion drives the low-order face density below the strict floor
     ! even though both inputs are above it and the six-face CFL is valid.
     rho=1.01e-10_dp
     l=0._dp
     l(1)=rho
     l(2)=-rho
     l(5)=0.55_dp*rho
     r=l
     r(2)=rho
     call limit_face(l,r,1,0.1_dp,high,low,limited,theta,cfl)
     error stop 'the low-order state was accepted'
  endif
  call limit_face(l,r,1,0.01_dp,high,low,limited,theta,cfl)
  if(theta/=1._dp.or.any(limited/=high))error stop 'the admissible flux changed'
  if(rank==0)write(*,'(A,20(1X,ES25.16E3))') 'PEAK_FACE_VALID',theta,cfl,low
#ifdef PEAK_TEST_MPI
  call MPI_Finalize(ierr)
#endif
end program peak_face_failure_test
