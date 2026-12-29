! This routine is linked only into the isolated uniform disc experiment.
! Evaluate the external Newtonian field at the actual Poisson solve time.
subroutine iv_disc_field(ilevel,clock)
  use amr_commons, only: dp,cosmo,pic,hydro,nrestart,use_bimond,ncpu,levelmin,nlevelmax,nstep_coarse, &
       g_ext_mond,a0_mond,units_time,t,dtnew,myid
  implicit none
  integer,intent(in)::ilevel
  logical,intent(in)::clock
  real(dp),parameter::end_code=1.63056015142840627d-1
  real(dp)::u,weight,now,delta,next_time
  integer,save::steps=0
  integer::unit,phase
  character(len=12),save::branch
  if(steps==0)then
     if(cosmo.or.pic.or..not.hydro.or.nrestart/=0.or.use_bimond.or.ncpu/=1)error stop "IV_RAMP domain"
     if(levelmin/=7.or.nlevelmax/=7.or.ilevel/=7.or.nstep_coarse/=0)error stop "IV_RAMP mesh"
     if(any(abs(g_ext_mond-[0d0,0d0,3.6d-11])>1d-24).or.abs(a0_mond-1.2d-8)>1d-22)error stop "IV_RAMP units"
     if(abs(units_time*end_code/3.15576d13-20d0)>1d-10)error stop "IV_RAMP time unit"
     open(newunit=unit,file='history.in',status='old',action='read')
     read(unit,*)branch,steps
     close(unit)
     if(steps/=200.and.steps/=400)error stop "IV_RAMP steps"
  endif
  if(nstep_coarse<0.or.nstep_coarse>steps)error stop "IV_RAMP endpoint"
  if(abs(t-end_code*real(nstep_coarse,dp)/steps)>1d-13)error stop "IV_RAMP clock mismatch"
  if(clock)then
     next_time=end_code*real(nstep_coarse+1,dp)/steps
     if(nstep_coarse+1==steps)next_time=end_code
     delta=next_time-t
     if(.not.(delta>0d0.and.delta<=dtnew(ilevel)))error stop "IV_RAMP CFL"
     if(myid==1)write(*,'(A,I6,4ES27.17)')'IV_RAMP ',nstep_coarse,t,g_ext_mond(3),dtnew(ilevel),delta
     dtnew(ilevel)=delta
     return
  endif
  now=20d0*t/end_code
  select case(branch)
  case('weak')
     u=0d0
  case('fast')
     u=(now-8d0)/2d0
  case('slow')
     u=now/10d0
  case('cycle')
     ! Traverse the same cubic up, down and up over the first 10 Myr.
     ! Multiplication by three permutes residues modulo 200 and 400.
     ! Folding the index preserves the histogram including both endpoints.
     phase=mod(3*min(nstep_coarse,steps/2),steps)
     phase=min(phase,steps-phase)
     u=2d0*real(phase,dp)/real(steps,dp)
  case default
     error stop "IV_RAMP history"
  end select
  u=min(1d0,max(0d0,u))
  weight=u*u*(3d0-2d0*u)
  g_ext_mond(3)=a0_mond*(0.003d0+0.027d0*weight)
end subroutine iv_disc_field
