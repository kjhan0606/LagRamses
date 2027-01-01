! Fourier synthesis on the uniform periodic mesh in ordinary volume coordinates.
! Input phases and longitudinal amplitudes follow bimond_chart_fields_at.
module bimond_chart_fft
  use iso_c_binding
  use ieee_arithmetic, only: ieee_is_finite
  use bimond_shared, only: bimond_shared_mode, bimond_dust_matter
  implicit none
  private
  include 'fftw3.f03'
  integer, parameter :: dp=c_double
  real(dp), parameter :: pi=acos(-1._dp)
  complex(dp), parameter :: eye=(0._dp,1._dp)
  public :: bimond_shared_grid, bimond_chart_grid, bimond_dust_grid
contains
  ! Use one real transform per sector so that roundoff from the larger
  ! field cannot enter the smaller one. FFTW's inverse is unnormalized.
  integer(c_int) function bimond_chart_grid(n,nm,modes,phase,amp,fields) &
       bind(C,name="bimond_chart_grid") result(status)
    integer(c_int), value :: n,nm
    integer(c_int), intent(in) :: modes(3,nm)
    real(dp), intent(in) :: phase(nm),amp(3,2,nm)
    real(dp), intent(inout) :: fields(10,2,n,n,n)
    real(dp), allocatable :: trial(:,:,:,:,:)
    complex(dp), allocatable :: basis(:,:),freq(:,:,:)
    real(dp), allocatable :: space(:,:,:)
    type(c_ptr) :: plan
    integer :: m,sector,ierr,slot,component,axis,pos(3),neg(3)
    real(dp) :: wave(3),half(3),sinc(3),window,length
    complex(dp) :: offset,c

    status=1
    if(n<4.or.nm<1)return
    if(.not.all(ieee_is_finite(phase)).or..not.all(ieee_is_finite(amp)))return
    do m=1,nm
       if(all(modes(:,m)==0).or.any(abs(real(modes(:,m),dp))>=n/2._dp))return
    enddo
    status=2
    ! A 64-bit byte count must represent the returned array.
    if(real(n,dp)**3*160._dp>=real(huge(0_c_int64_t),dp))return
    allocate(basis(0:3,nm),freq(n/2+1,n,n),space(n,n,n),trial(10,2,n,n,n),stat=ierr)
    if(ierr/=0)return
    do m=1,nm
       wave=real(modes(:,m),dp)
       length=norm2(wave)
       half=pi*wave/n
       sinc=1
       where(modes(:,m)/=0)sinc=sin(half)/half
       window=product(sinc)
       offset=0.5_dp*exp(eye*(phase(m)+sum(half)))
       basis(0,m)=-2*pi*length*window*offset
       ! The face window spans the two transverse axes only.
       basis(1:3,m)=-eye*offset*exp(eye*half)*(wave/length)*(window/sinc)
    enddo
    plan=fftw_plan_dft_c2r_3d(n,n,n,freq,space,FFTW_ESTIMATE)
    if(.not.c_associated(plan))return
    status=3
    do slot=1,10
       component=1
       axis=0
       if(slot>1)then
          component=1+(slot-2)/3
          axis=1+mod(slot-2,3)
       endif
       do sector=1,2
          freq=0
          do m=1,nm
             c=basis(axis,m)*amp(component,sector,m)
             ! The x=0 plane stores both halves of each conjugate pair.
             ! All other negative x modes are implicit in FFTW's layout.
             if(modes(1,m)>=0)then
                pos=1+modulo(modes(:,m),n)
                freq(pos(1),pos(2),pos(3))=freq(pos(1),pos(2),pos(3))+c
             endif
             if(modes(1,m)<=0)then
                neg=1+modulo(-modes(:,m),n)
                freq(neg(1),neg(2),neg(3))=freq(neg(1),neg(2),neg(3))+conjg(c)
             endif
          enddo
          call fftw_execute_dft_c2r(plan,freq,space)
          if(.not.all(ieee_is_finite(space)))then
             call fftw_destroy_plan(plan)
             return
          endif
          trial(slot,sector,:,:,:)=space
       enddo
    enddo
    call fftw_destroy_plan(plan)
    fields=trial
    status=0
  end function

  ! Advance the complete set of scalar amplitudes before publishing either
  ! the new state or its mesh. A zero time interval projects initial data.
  integer(c_int) function bimond_shared_grid(a0,a1,mass,vac,box,n,nm,modes,phase,steps,states,fields) &
       bind(C,name="bimond_shared_grid") result(status)
    real(dp), value :: a0,a1,mass,vac,box
    integer(c_int), value :: n,nm,steps
    integer(c_int), intent(in) :: modes(3,nm)
    real(dp), intent(in) :: phase(nm)
    real(dp), intent(inout) :: states(4,nm),fields(10,2,n,n,n)
    real(dp), allocatable :: y(:,:),amp(:,:,:)
    integer :: m,ierr
    status=1
    if(nm<1.or.n<4.or.steps<1)return
    if(.not.all(ieee_is_finite(phase)))return
    status=5
    allocate(y(4,nm),amp(3,2,nm),stat=ierr)
    if(ierr/=0)return
    y=states
    amp=0
    do m=1,nm
       status=bimond_shared_mode(a0,a1,mass,vac,box,n,modes(:,m),steps,y(:,m),amp(:,:,m))
       if(status/=0)return
    enddo
    status=bimond_chart_grid(n,nm,modes,phase,amp,fields)
    if(status==2)status=5
    if(status==0)states=y
  end function

  ! Evolve longitudinal matter amplitudes before transforming the two
  ! sectors. Keep all four amplitudes for a restart, even when the rounded
  ! mesh fields agree. No subtraction of the reconstructed grids is needed.
  integer(c_int) function bimond_dust_grid(a0,a1,mass,box,n,nm,modes,phase,states,fields) &
       bind(C,name="bimond_dust_grid") result(status)
    real(dp), value :: a0,a1,mass,box
    integer(c_int), value :: n,nm
    integer(c_int), intent(in) :: modes(3,nm)
    real(dp), intent(in) :: phase(nm)
    real(dp), intent(inout) :: states(4,nm),fields(10,2,n,n,n)
    real(dp), allocatable :: y(:,:),amp(:,:,:)
    integer :: m,ierr
    status=1
    if(nm<1.or.n<4)return
    if(.not.all(ieee_is_finite(phase)))return
    status=5
    allocate(y(4,nm),amp(3,2,nm),stat=ierr)
    if(ierr/=0)return
    y=states
    amp=0
    do m=1,nm
       status=bimond_dust_matter(a0,a1,mass,box,n,modes(:,m),y(:,m),amp(:,:,m))
       if(status/=0)return
    enddo
    status=bimond_chart_grid(n,nm,modes,phase,amp,fields)
    if(status==2)status=5
    if(status==0)states=y
  end function
end module
