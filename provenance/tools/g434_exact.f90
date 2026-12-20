program g434_exact
  use amr_parameters
  use hydro_parameters
  use ieee_arithmetic
  implicit none
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar)::uin
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,ndim)::gravin
  real(dp),dimension(nvector,2,0:3,0:3,nvar,ndim)::uouter
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim)::flux
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,2,ndim)::tmp
  real(dp)::dt,dx,den,heat,v(3),grad(3),vel(3),minheat,q(5)
  real(dp),allocatable::u(:,:,:,:),next(:,:,:,:)
  integer::f,steps,method,pad,step,i,j,k,x,y,z,id,ios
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
  open(21,file='cases.txt',action='read',status='old')
  open(22,file='states.txt',action='write',status='new')
  do
     read(21,*,iostat=ios)id,f,steps,method,den,heat,v,grad
     if(ios<0)exit
     if(ios/=0.or.steps<1.or.steps>16.or.f<1.or.f>steps.or.method<1.or.method>4)error stop 'bad case'
     dx=1.d0/(4096*f)
     dt=.085d0/steps
     riemann='hllc'
     slope_type=1
     if(method==1)slope_type=2
     if(method>=3)riemann='llf'
     if(method==4)slope_type=9
     ! Two cells of stencil per face per update. Only the interior oct survives.
     pad=2*steps
     allocate(u(-pad:1+pad,-pad:1+pad,-pad:1+pad,nvar),next(-pad:1+pad,-pad:1+pad,-pad:1+pad,nvar))
     u=0.d0
     do k=-pad,1+pad
        do j=-pad,1+pad
           do i=-pad,1+pad
              vel=v+grad*[i,j,k]
              u(i,j,k,1)=den
              u(i,j,k,2:4)=den*vel
              u(i,j,k,5)=heat+den*(.5d0*sum(vel**2)+sum(grad**2)/24.d0)
              u(i,j,k,7:8)=den*[.76d0,.24d0]
           enddo
        enddo
     enddo
     minheat=huge(1.d0)
     do step=1,steps
        pad=pad-2
        do k=-pad,pad,2
           do j=-pad,pad,2
              do i=-pad,pad,2
                 uin(1,:,:,:,:)=u(i-2:i+3,j-2:j+3,k-2:k+3,:)
                 call unsplit(uin,gravin,flux,tmp,dx,dx,dx,dt,1,uouter)
                 do z=1,2
                    do y=1,2
                       do x=1,2
                          next(i+x-1,j+y-1,k+z-1,:)=u(i+x-1,j+y-1,k+z-1,:) &
                              +(flux(1,x,y,z,:,1)-flux(1,x+1,y,z,:,1)) &
                              +(flux(1,x,y,z,:,2)-flux(1,x,y+1,z,:,2)) &
                              +(flux(1,x,y,z,:,3)-flux(1,x,y,z+1,:,3))
                          q=next(i+x-1,j+y-1,k+z-1,1:5)
                          if(.not.all(ieee_is_finite(q)).or.q(1)<=0.d0)error stop 'invalid state'
                          minheat=min(minheat,q(5)-0.5d0*sum(q(2:4)**2)/q(1))
                       enddo
                    enddo
                 enddo
              enddo
           enddo
        enddo
        if(minheat<=0.d0)error stop 'nonpositive energy'
        u(-pad:1+pad,-pad:1+pad,-pad:1+pad,:)=next(-pad:1+pad,-pad:1+pad,-pad:1+pad,:)
     enddo
     if(pad/=0)error stop 'incorrect domain'
     write(22,'(i0,6(1x,es26.17e3))')id,u(0,0,0,1:5),minheat
     deallocate(u,next)
  enddo
  close(21)
  close(22)
end program
