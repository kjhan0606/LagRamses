! Exercise the cooling holdback with both compiled tracer layouts.
program test_rar_early_gas
  use amr_commons
  use hydro_commons
  implicit none
  include 'mpif.h'
  integer :: ierr, cells, lev, wanted(33)

  call MPI_INIT(ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD,ncpu,ierr)
  if(ncpu/=1.or.(nvar/=18.and.nvar/=19))error stop 1
  myid=1; ordering='hilbert'
  cosmo=.true.; hydro=.true.; pic=.true.; poisson=.true.; cooling=.true.
  boxlen=1._dp; boxlen_ini=100._dp; h0=67.36_dp; aexp=.02_dp
  omega_b=.0493017_dp; omega_m=merge(omega_b,.315_dp,nvar==19)
  rar_composite_birth=nvar==19; rar_adaptive_birth=nvar==18
  ivar_refine=merge(0,18,rar_composite_birth)
  nlevelmax_part=5; levelmin=3; nlevelmax=10
  q_refine_holdback=.true.; nlevel_collapse=0; rar_birth_level=7; rar_birth_cut=.5_dp
  ncoarse=1; ngridmax=4; amr_block_size=2; cells=ncoarse+twotondim*ngridmax
  if(cells/=size(wanted))error stop 2
  allocate(numbtot(1,10),active(10),reception(1,10),emission(1,10))
  allocate(flag1(cells),uold(cells,nvar))
  lev=6
  numbtot=0; numbtot(1,lev)=2
  active(lev)%ngrid=2
  allocate(active(lev)%igrid(2))
  active(lev)%igrid=[1,4]
  reception(1,lev)%ngrid=0; emission(1,lev)%ngrid=0
  ! Exact threshold of eight. Only odd offsets in the first block and
  ! even offsets in the second are active. The first cell is coarse.
  mass_sph=0.5_dp**(3*lev); m_refine=8._dp
  uold=0._dp; uold(:,1)=8._dp; uold(:,nvar)=4._dp
  if(nvar==19)uold(:,18)=7._dp
  uold([1,2,3,6,8,19,33],nvar)=5._dp
  uold(6,1)=7.99_dp
  flag1=0; flag1(8)=1; nflag=1; wanted=flag1
  init=.false.
  call userflag_fine(lev)
  if(any(flag1/=wanted).or.nflag/=1)error stop 3
  rar_early_gas_refine=.true.; init=.true.
  call userflag_fine(lev)
  if(any(flag1/=wanted).or.nflag/=1)error stop 4
  init=.false.;dr_proper=100._dp
  call userflag_fine(lev)
  if(any(flag1/=wanted).or.nflag/=1)error stop 5
  dr_proper=0._dp
  call userflag_fine(lev)
  wanted([2,19,33])=1
  if(any(flag1/=wanted).or.nflag/=4)error stop 6
  call userflag_fine(lev)
  if(any(flag1/=wanted).or.nflag/=4)error stop 7
  print '(a,i0,a)', 'PASS early gas refinement NVAR=',nvar,' new=3 preserved=1'
  call MPI_FINALIZE(ierr)
end program
