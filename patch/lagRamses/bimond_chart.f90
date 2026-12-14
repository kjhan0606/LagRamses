! Linear diagnostic only. The supplied maps contain the scalar dynamics.
! Counts and velocities use the ordinary chart for BOTH sectors.
module bimond_chart
  use iso_c_binding, only: dp=>c_double, c_int
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: bimond_chart_step
contains
  integer(c_int) function bimond_chart_step(a0,a1,k,transition,readout,state,force) &
       bind(C,name="bimond_chart_step") result(status)
    real(dp),value :: a0,a1,k
    real(dp),intent(in) :: transition(12,12),readout(2,12)
    real(dp),intent(inout) :: state(12),force(2)
    real(dp),parameter :: wave=2._dp*acos(-1._dp)
    real(dp) :: local(12),next(12),acc(2),box

    status=1
    if(.not.all(ieee_is_finite([a0,a1,k])))return
    if(min(a0,a1,k)<=0._dp)return
    if(.not.all(ieee_is_finite(transition)).or..not.all(ieee_is_finite(readout)))return
    if(.not.all(ieee_is_finite(state)))return
    ! One wavelength per comoving box. dtau/dt_code = a^2.
    box=wave/k
    if(.not.ieee_is_finite(box).or.box<=0._dp)return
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
