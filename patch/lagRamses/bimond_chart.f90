! Linear diagnostic only. The supplied maps contain the scalar dynamics.
! Counts and velocities use the ordinary chart for BOTH sectors.
module bimond_chart
  use iso_c_binding, only: dp=>c_double, c_int
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: bimond_chart_step, bimond_chart_mode
contains
  integer(c_int) function bimond_chart_step(a0,a1,k,transition,readout,state,force) &
       bind(C,name="bimond_chart_step") result(status)
    real(dp),value :: a0,a1,k
    real(dp),intent(in) :: transition(12,12),readout(2,12)
    real(dp),intent(inout) :: state(12),force(2)
    real(dp),parameter :: wave=2._dp*acos(-1._dp)
    status=1
    if(.not.ieee_is_finite(k).or.k<=0._dp)return
    status=advance(a0,a1,wave,wave/k,transition,readout,state,force)
  end function

  ! Longitudinal sine amplitudes in a common box. The caller supplies
  ! maps for this exact physical k and the matching cosine count mode.
  integer(c_int) function bimond_chart_mode(a0,a1,k,box,mesh,mode,transition,readout,state,force) &
       bind(C,name="bimond_chart_mode") result(status)
    real(dp),value :: a0,a1,k,box
    integer(c_int),value :: mesh
    integer(c_int),intent(in) :: mode(3)
    real(dp),intent(in) :: transition(12,12),readout(2,12)
    real(dp),intent(inout) :: state(12),force(2)
    real(dp) :: wave

    status=1
    if(.not.all(ieee_is_finite([box,k])))return
    if(mesh<4.or.min(box,k)<=0._dp)return
    if(any(abs(real(mode,dp))>=0.5_dp*mesh))return
    wave=2._dp*acos(-1._dp)*norm2(real(mode,dp))
    if(wave==0._dp.or.abs(k*box-wave)>1.e-12_dp*wave)return
    status=advance(a0,a1,wave,box,transition,readout,state,force)
  end function

  integer(c_int) function advance(a0,a1,wave,box,transition,readout,state,force) result(status)
    real(dp),intent(in) :: a0,a1,wave,box,transition(12,12),readout(2,12)
    real(dp),intent(inout) :: state(12),force(2)
    real(dp) :: local(12),next(12),acc(2)

    status=1
    if(.not.all(ieee_is_finite([a0,a1,box])))return
    if(min(a0,a1,box)<=0._dp)return
    if(.not.all(ieee_is_finite(transition)).or..not.all(ieee_is_finite(readout)))return
    if(.not.all(ieee_is_finite(state)))return
    ! dtau/dt_code = a^2. Use the full box length for drifts and accelerations.
    local=state
    local(1:2)=-wave*state(1:2)
    local(3:4)=state(3:4)*box/a0**2
    ! Keep the other eight scalar coordinates in the producer's units.
    next=matmul(transition,local)
    acc=matmul(readout,next)*a1**4/box
    next(1:2)=-next(1:2)/wave
    next(3:4)=next(3:4)*a1**2/box
    status=2
    if(.not.all(ieee_is_finite(next)).or..not.all(ieee_is_finite(acc)))return
    state=next
    force=acc
    status=0
  end function
end module
