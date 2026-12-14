! Linear chart amplitudes only. No nonlinear forces or background mass.
module bimond_chart_fields
  use iso_c_binding, only: dp=>c_double, c_int
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: bimond_chart_fields_at
contains
  ! Evaluate a batch of cells in a periodic unit cube. indices are zero-based xyz.
  ! amplitudes(:,sector,m) = longitudinal displacement, drift, acceleration.
  ! fields(:,sector,cell) = contrast, then upper xyz face averages in that order.
  integer(c_int) function bimond_chart_fields_at(mesh,ncell,nmode,indices,modes,phase,amplitudes,fields) &
       bind(C,name="bimond_chart_fields_at") result(status)
    integer(c_int),value :: mesh,ncell,nmode
    integer(c_int),intent(in) :: indices(3,ncell),modes(3,nmode)
    real(dp),intent(in) :: phase(nmode),amplitudes(3,2,nmode)
    real(dp),intent(inout) :: fields(10,2,ncell)
    real(dp),parameter :: pi=acos(-1._dp)
    real(dp),allocatable :: trial(:,:,:)
    real(dp) :: angle,window,axis(3),norm,half(3),sinc(3),face(3),density
    integer :: m,i,j,first,ierr

    status=1
    if(mesh<4.or.min(ncell,nmode)<1)return
    if(any(indices<0).or.any(indices>=mesh))return
    if(.not.all(ieee_is_finite(phase)).or..not.all(ieee_is_finite(amplitudes)))return
    do m=1,nmode
       if(all(modes(:,m)==0).or.any(abs(real(modes(:,m),dp))>=mesh/2._dp))return
    enddo
    status=2
    allocate(trial(10,2,ncell),stat=ierr)
    if(ierr/=0)return
    trial=0._dp
    do m=1,nmode
       axis=real(modes(:,m),dp)
       norm=norm2(axis)
       half=pi*axis/mesh
       sinc=1._dp
       where(half/=0._dp)sinc=sin(half)/half
       window=product(sinc)
       do i=1,ncell
          angle=dot_product(2._dp*real(indices(:,i),dp)+1._dp,half)+phase(m)
          density=-2._dp*pi*norm*window*cos(angle)
          face=axis/norm*(window/sinc)*sin(angle+half)
          trial(1,:,i)=trial(1,:,i)+density*amplitudes(1,:,m)
          do j=1,3
             first=2+3*(j-1)
             trial(first:first+2,1,i)=trial(first:first+2,1,i)+face*amplitudes(j,1,m)
             trial(first:first+2,2,i)=trial(first:first+2,2,i)+face*amplitudes(j,2,m)
          enddo
       enddo
    enddo
    if(.not.all(ieee_is_finite(trial)))return
    fields=trial
    status=0
  end function
end module
