program test_sonic_slope
  use amr_parameters
  use hydro_parameters
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  real(dp),allocatable :: q(:,:,:,:,:),d(:,:,:,:,:,:),original(:,:,:,:,:,:)
  integer :: i,j,k
  real(dp) :: norm,expected(3,3)
  if(ndim/=3.or.nener/=0.or.nvector<2.or.nvar<5)error stop 'invalid test build'
  allocate(q(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar))
  allocate(d(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar,ndim))
  allocate(original,mold=d)
  gamma=5d0/3d0
  q=0d0;d=0d0;original=0d0
  do k=ku1,ku2
     do j=ju1,ju2
        do i=iu1,iu2
           q(:,i,j,k,1)=2d0+0.125d0*i
           q(:,i,j,k,5)=q(:,i,j,k,1)/gamma
           q(1,i,j,k,2:4)=[3d0*i+4d0*j,-12d0*k,0d0]
           q(2,i,j,k,2:4)=[0.125d0*i,0.25d0*j,0d0]
           if(nvar>5)q(:,i,j,k,6:nvar)=0.25d0+0.01d0*k
        enddo
     enddo
  enddo
  slope_type=1
  call uslope(q,original,1d0,0.01d0,2)
  slope_type=9
  call uslope(q,d,1d0,0.01d0,2)
  do k=ku1+1,ku2-1
     do j=ju1+1,ju2-1
        do i=iu1+1,iu2-1
           if(any(d(2,i,j,k,:,:)/=original(2,i,j,k,:,:)))error stop 'subsonic gradient changed'
           if(any(d(1,i,j,k,1,:)/=original(1,i,j,k,1,:)))error stop 'density slope changed'
           if(any(d(1,i,j,k,5:,:)/=original(1,i,j,k,5:,:)))error stop 'scalar slope changed'
           norm=sqrt(sum(d(1,i,j,k,2:4,:)**2))
           if(.not.ieee_is_finite(norm).or.abs(norm-1d0)>1d-13)error stop 'sound speed cap'
           expected=original(1,i,j,k,2:4,:)/13d0
           if(maxval(abs(d(1,i,j,k,2:4,:)-expected))>1d-13)error stop 'slope direction'
        enddo
     enddo
  enddo
  original=d
  q(:,:,:,:,2:4)=q(:,:,:,:,2:4)+4096d0
  call uslope(q,d,1d0,0.01d0,2)
  if(any(d/=original))error stop 'uniform boost changed the limiter'
  q(:,:,:,:,2:4)=4096d0
  call uslope(q,d,1d0,0.01d0,2)
  if(any(d(:,:,:,:,2:4,:)/=0d0))error stop 'uniform translation'
  print '(a)','PASS 3D minmod sound speed slope checks'
end program
