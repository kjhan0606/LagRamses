! Diagnostic for the uniform 3D gas parent only. All remaining fields
! are passive densities. Fluxes already contain dt/dx.
module peak_face_kernel
  use iso_fortran_env, only: dp=>real64, error_unit
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: kick, internal, limit_face
contains
  pure function kick(raw,g,dt) result(u)
    real(dp),intent(in)::raw(18),g(3),dt
    real(dp)::u(18),h(3)
    h=0.5_dp*dt*g
    u=raw
    u(2:4)=raw(2:4)+raw(1)*h
    u(5)=raw(5)+dot_product(h,raw(2:4)+0.5_dp*raw(1)*h)
  end function

  pure real(dp) function internal(u)
    real(dp),intent(in)::u(18)
    internal=u(5)-0.5_dp*sum(u(2:4)**2)/u(1)
  end function

  pure logical function valid(u)
    real(dp),intent(in)::u(18)
    valid=.false.
    if(.not.all(ieee_is_finite(u)).or.u(1)<=1.d-10)return
    valid=internal(u)>0.d0.and.minval(u(6:18))>=0.d0
  end function

  subroutine physical(u,d,f,speed)
    real(dp),intent(in)::u(18)
    integer,intent(in)::d
    real(dp),intent(out)::f(18),speed
    real(dp)::p,v
    if(.not.valid(u))then
       write(error_unit,'(A,1X,I0,18(1X,ES25.16E3))') 'PEAK_FACE_INPUT',d,u
       call fail_face('inadmissible face input')
    endif
    p=(2.d0/3.d0)*internal(u)
    v=u(1+d)/u(1)
    f=v*u
    f(1+d)=f(1+d)+p
    f(5)=f(5)+v*p
    speed=abs(v)+sqrt((5.d0/3.d0)*p/u(1))
  end subroutine

  subroutine limit_face(l,r,d,lambda,high,low,limited,theta,cfl)
    real(dp),intent(in)::l(18),r(18),lambda,high(18)
    integer,intent(in)::d
    real(dp),intent(out)::low(18),limited(18),theta,cfl
    real(dp)::fl(18),fr(18),al,ar,a
    integer::j
    if(.not.all(ieee_is_finite(high)))then
       write(error_unit,'(A,1X,I0,18(1X,ES25.16E3))') 'PEAK_FACE_HIGH',d,high
       call fail_face('nonfinite flux')
    endif
    call physical(l,d,fl,al)
    call physical(r,d,fr,ar)
    a=max(al,ar)
    cfl=6.d0*lambda*a
    if(cfl>=1.d0.or.cfl<=0.d0)then
       write(error_unit,'(A,1X,I0,2(1X,ES25.16E3))') 'PEAK_FACE_CFL',d,lambda,cfl
       call fail_face('outside six-face CFL bound')
    endif
    low=0.5d0*lambda*(fl+fr-a*(r-l))
    if(.not.allowed(low))then
       write(error_unit,'(A,1X,I0,2(1X,ES25.16E3))') 'PEAK_FACE_LOW_ORDER',d,lambda,cfl
       write(error_unit,'(A,18(1X,ES25.16E3))') 'PEAK_FACE_LEFT',l
       write(error_unit,'(A,18(1X,ES25.16E3))') 'PEAK_FACE_RIGHT',r
       write(error_unit,'(A,18(1X,ES25.16E3))') 'PEAK_FACE_LOW_FLUX',low
       write(error_unit,'(A,18(1X,ES25.16E3))') 'PEAK_FACE_LOW_LEFT',l+6.d0*(lambda*fl-low)
       write(error_unit,'(A,18(1X,ES25.16E3))') 'PEAK_FACE_LOW_RIGHT',r+6.d0*(low-lambda*fr)
       call fail_face('low order direction failed')
    endif
    limited=high
    theta=1.d0
    do j=1,52
       if(allowed(limited))return
       theta=0.5d0*theta
       limited=low+theta*(high-low)
    enddo
    theta=0.d0
    limited=low
  contains
    logical function allowed(f)
      real(dp),intent(in)::f(18)
      allowed=valid(l+6.d0*(lambda*fl-f)).and.valid(r+6.d0*(f-lambda*fr))
    end function
  end subroutine
  subroutine fail_face(message)
    character(*),intent(in)::message
    write(error_unit,'(A)') message
    flush(error_unit)
    error stop 1
  end subroutine fail_face
end module
