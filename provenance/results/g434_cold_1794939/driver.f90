program g434_cold
  use amr_parameters
  use hydro_parameters
  use ieee_arithmetic
  implicit none
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar)::uin
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,ndim)::gravin
  real(dp),dimension(nvector,2,0:3,0:3,nvar,ndim)::uouter
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim)::flux
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,2,ndim)::tmp
  real(dp)::dt,dx,cube(-1:4,-1:4,-1:4,21),du(5,2,2,2),boundary(5,2,2,2,3)
  integer::n,i,j,k,id,method,split
  if(nvar/=18.or.ndim/=3.or.iu1/=-1.or.iu2/=4)error stop 'layout'
  gamma=5.d0/3.d0
  smallr=1.d-10
  smallc=1.d-10
  scheme='muscl'
  pressure_fix=.false.
  dx=1.d0/4096
  uouter=0.d0
  uin=0.d0
  gravin=0.d0
  open(21,file='stencils.bin',access='stream',form='unformatted',status='old')
  open(22,file='increments.bin',access='stream',form='unformatted',status='new')
  read(21)n
  if(n<1.or.n>4096)error stop 'invalid block count'
  do id=1,n
     read(21)cube
     if(.not.all(ieee_is_finite(cube)).or.minval(cube(:,:,:,1))<=smallr)error stop 'invalid input'
     do split=0,1
        dt=.085d0/(2**split)
        do method=1,4
           riemann='hllc'
           slope_type=1
           if(method==1)slope_type=2
           if(method>=3)riemann='llf'
           if(method==4)slope_type=9
           uin(1,:,:,:,:)=cube(:,:,:,1:18)
           gravin(1,:,:,:,:)=cube(:,:,:,19:21)
           call unsplit(uin,gravin,flux,tmp,dx,dx,dx,dt,1,uouter)
           do k=1,2
              do j=1,2
                 do i=1,2
                    du(:,i,j,k)=flux(1,i,j,k,1:5,1)-flux(1,i+1,j,k,1:5,1) &
                         +flux(1,i,j,k,1:5,2)-flux(1,i,j+1,k,1:5,2) &
                         +flux(1,i,j,k,1:5,3)-flux(1,i,j,k+1,1:5,3)
                 enddo
                 boundary(:,1,j,k,1)=flux(1,1,j,k,1:5,1)
                 boundary(:,2,j,k,1)=flux(1,3,j,k,1:5,1)
                 boundary(:,1,j,k,2)=flux(1,j,1,k,1:5,2)
                 boundary(:,2,j,k,2)=flux(1,j,3,k,1:5,2)
                 boundary(:,1,j,k,3)=flux(1,j,k,1,1:5,3)
                 boundary(:,2,j,k,3)=flux(1,j,k,3,1:5,3)
              enddo
           enddo
           write(22)du,boundary
        enddo
     enddo
  enddo
  close(21)
  close(22)
end program
