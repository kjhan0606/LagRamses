! Exercise the production update_time with two fine calls per coarse step.
program restart_clock
  use amr_commons, only: dp, myid, ncpu, cosmo, hydro, pic, ncontrol, nstepmax, nstep, &
       nstep_coarse, nstep_coarse_old, restart_totals_pending, output_done, noutput, tout, aout, &
       n_frw, aexp_frw, hexp_frw, tau_frw, t_frw, t, aexp, dtnew, aexp_old, &
       epot_tot, epot_tot_old, epot_tot_int, ekin_tot, const
  use hydro_commons, only: mass_tot, mass_tot_0
  use mpi_mod
  implicit none
  integer :: info
  real(dp) :: reference
  call MPI_INIT(info)
  myid=1
  ncpu=1
  cosmo=.true.
  hydro=.true.
  pic=.false.
  ncontrol=1000
  nstepmax=100
  noutput=1
  aout(1)=1.1_dp
  tout(1)=1.e30_dp
  n_frw=2
  allocate(aexp_frw(0:2),hexp_frw(0:2),tau_frw(0:2),t_frw(0:2))
  tau_frw=[0._dp,-1._dp,-2._dp]
  aexp_frw=[.5_dp,.375_dp,.25_dp]
  hexp_frw=1._dp
  t_frw=[1._dp,.5_dp,0._dp]
  dtnew(2)=.25_dp
  t=-2._dp
  aexp=.25_dp
  nstep=1
  nstep_coarse=0
  nstep_coarse_old=0
  epot_tot=-3._dp
  ekin_tot=1._dp
  mass_tot=2._dp
  if(restart_totals_pending)error stop 1
  call update_time(2)
  if(const/=0.or.mass_tot_0/=0.or.epot_tot_old/=0)error stop 2

  ! The first saved coarse endpoint has no earlier potential sample.
  nstep_coarse=1
  nstep_coarse_old=1
  restart_totals_pending=.true.
  output_done=.true.
  call update_time(2)
  if(restart_totals_pending.or..not.output_done)error stop 3
  if(const/=-2.or.mass_tot_0/=2.or.epot_tot_old/=-3.or.epot_tot_int/=0)error stop 4
  if(aexp_old/=.28125_dp)error stop 5
  output_done=.false.

  ! A later HDF5 restart already has history. Accumulate exactly once.
  nstep_coarse=2
  nstep_coarse_old=2
  restart_totals_pending=.true.
  epot_tot_int=-.125_dp
  epot_tot=-5._dp
  reference=epot_tot_int-4._dp*log(.3125_dp/.28125_dp)
  call update_time(2)
  if(restart_totals_pending.or.abs(epot_tot_int-reference)>1.e-13_dp)error stop 6
  epot_tot=-17._dp
  call update_time(2)
  if(abs(epot_tot_int-reference)>1.e-13_dp.or.epot_tot_old/=-5.or.aexp_old/=.3125_dp)error stop 7

  ! The next coarse update uses the ordinary counter path.
  nstep_coarse=3
  epot_tot=-7._dp
  reference=reference-6._dp*log(.375_dp/.3125_dp)
  call update_time(2)
  if(abs(epot_tot_int-reference)>1.e-13_dp.or.nstep_coarse_old/=3)error stop 8
  if(const/=-2.or.mass_tot_0/=2.or.epot_tot_old/=-7.or.aexp_old/=.375_dp)error stop 9
  print *, 'PASS initial state, first and later restored totals, subcycling, next coarse step'
  call MPI_FINALIZE(info)
end program restart_clock
