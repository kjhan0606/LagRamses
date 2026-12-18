subroutine peak_unsplit(uin,gravin,flux,tmp,dx,dy,dz,dt,ngrid,uouter)
#ifdef STELLAR_RADIOACTIVE
  use stellar_radioactive_runtime, only: radioactive_limit_faces
#endif
#ifdef DUST_DYNAMICS
  use dust_dynamics_runtime, only: dust_dynamics_unsplit
#endif
  use amr_parameters
  use const             
  use hydro_parameters
  implicit none 

  integer ::ngrid
  real(dp)::dx,dy,dz,dt

  ! Input states
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::uin 
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim)::gravin,zero_accel 
  real(dp),dimension(1:nvector,1:2,0:3,0:3,1:nvar,1:ndim),intent(in)::uouter
  real(dp),dimension(1:nvector,1:2,0:3,0:3,1:nvar,1:ndim)::qouter

  ! Output fluxes
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:nvar,1:ndim)::flux
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:2   ,1:ndim)::tmp 

  logical,save::first=.true.
  zero_accel=0.0_dp
  if(first)then
     write(*,'(A)') 'PEAK_ZERO_PREDICTOR'
     first=.false.
  end if
  call unsplit(uin,zero_accel,flux,tmp,dx,dy,dz,dt,ngrid,uouter)
end subroutine peak_unsplit
