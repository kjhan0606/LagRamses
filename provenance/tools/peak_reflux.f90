! Offline 2:1 interface test. Inputs are the two actual receiving states
! after their respective half kicks, never the interpolated ghost state.
module peak_reflux
  use iso_fortran_env, only: dp=>real64
  use ieee_arithmetic, only: ieee_is_finite
  use peak_face_kernel, only: limit_face
  implicit none
contains
  subroutine interface_flux(coarse,fine,side,d,lc,lf,high,limited,theta,cfl)
    real(dp),intent(in)::coarse(18),fine(18),lc,lf,high(18)
    integer,intent(in)::side,d
    real(dp),intent(out)::limited(18),theta,cfl
    real(dp)::l(18),r(18),cap,low(18),trial(18)
    if(abs(side)/=1.or.d<1.or.d>3)error stop 'invalid direction'
    if(.not.all(ieee_is_finite([lc,lf])).or.min(lc,lf)<=0)error stop 'invalid step'
    if(lf>2*lc*(1+16*epsilon(lc)))error stop 'fine step longer than parent'
    ! side is the outward normal from coarse to fine. Use the larger
    ! Courant factor on both sides. The smaller directional state is a
    ! convex combination with its initial state. Return fine units.
    l=merge(coarse,fine,side==1)
    r=merge(fine,coarse,side==1)
    cap=max(lc,lf)
    call limit_face(l,r,d,cap,high*(cap/lf),low,trial,theta,cfl)
    if(theta==1.d0)then
       limited=high
    else
       limited=trial*(lf/cap)
    endif
  end subroutine
end module

program check_reflux
  use peak_reflux
  implicit none
  integer::side,d,io
  real(dp)::coarse(18),fine(18),lc,lf,high(18),flux(18),theta,cfl
  do
     read(*,*,iostat=io)side,d,lc,lf,coarse,fine,high
     if(io<0)exit
     if(io/=0)error stop 'invalid row'
     call interface_flux(coarse,fine,side,d,lc,lf,high,flux,theta,cfl)
     write(*,'(20(ES26.17E3,1X))')theta,cfl,flux
  enddo
end program
