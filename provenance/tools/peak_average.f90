! Cold gas with u=x, unit density, constant pressure, no gravity or cooling.
program peak_average
  use amr_parameters
  use hydro_parameters
  use peak_face_kernel, only: limit_face, internal
  use ieee_arithmetic
  implicit none
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar)::uin
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,ndim)::gravin
  real(dp),dimension(nvector,2,0:3,0:3,nvar,ndim)::uouter
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim)::flux
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,2,ndim)::tmp
  integer::ix,it,lo,hi,l,i,k,m,nlimited,mode
  real(dp)::dx,dt,x,t,eth,exact,rho,state(18,-16:16),next(18,-16:16),faces(18,-16:16)
  real(dp)::llf(18),limited(18),theta,cfl,hi_flux(18),res(18),plain(18),error
  gamma=5.d0/3.d0
  smallr=1.d-10
  smallc=1.d-10
  scheme='muscl'
  riemann='hllc'
  pressure_fix=.false.
  slope_type=1
  eth=1.d-4
  gravin=0.d0
  uouter=0.d0
  dt=0.005d0
  t=8*dt
  rho=1.d0/(1.d0+t)
  write(*,'(A)')'ix mode limited_faces dx density exact_density energy exact_mean_energy abs_energy_error'
  do ix=0,8
     dx=1.d0/2**ix
     exact=eth*rho**gamma+rho**3*dx**2/24.d0
     do mode=0,1
        state=0.d0
        nlimited=0
        do i=-16,16
           x=i*dx
           state(1,i)=1.d0
           state(2,i)=x
           state(5,i)=eth+0.5d0*x*x+dx**2/24.d0
           state(6,i)=0.76d0
           state(7,i)=0.24d0
        enddo
        do it=1,8
           hi=16-2*it
           lo=-hi
           ! One vector lane per face. Cells 0 and 1 straddle the interface.
           m=hi-lo+2
           if(m>nvector)error stop 'lanes'
           uin=0.d0
           do i=lo,hi+1
              l=i-lo+1
              do k=iu1,iu2
                 uin(l,k,:,:,:)=spread(spread(state(:,max(lo-2,min(hi+2,i+k-1))),1,ju2-ju1+1),2,ku2-ku1+1)
              enddo
           enddo
           call unsplit(uin,gravin,flux,tmp,dx,dx,dx,dt,m,uouter)
           do i=lo,hi+1
              l=i-lo+1
              hi_flux=flux(l,1,1,1,:,1)
              call limit_face(state(:,i-1),state(:,i),1,dt/dx,hi_flux,llf,limited,theta,cfl)
              if(theta<1.d0)nlimited=nlimited+1
              faces(:,i)=merge(limited,hi_flux,mode==1)
           enddo
           do i=lo,hi
              next(:,i)=state(:,i)+faces(:,i)-faces(:,i+1)
              if(internal(next(:,i))<=0.d0.or.next(1,i)<=0.d0)error stop 'thermal'
              if(abs(sum(next(6:7,i))-next(1,i))>1.d-12)error stop 'tracer'
           enddo
           res=sum(next(:,lo:hi)-state(:,lo:hi),dim=2)-faces(:,lo)+faces(:,hi+1)
           if(maxval(abs(res))>1.d-11)error stop 'flux balance'
           state(:,lo:hi)=next(:,lo:hi)
        enddo
        if(abs(state(2,0))>1.d-12.or..not.all(ieee_is_finite(state(:,0))))error stop 'central state'
        if(mode==0)plain=state(:,0)
        if(mode==1.and.nlimited==0.and.any(plain/=state(:,0)))error stop 'inactive limiter'
        error=abs(state(5,0)-exact)
        write(*,'(3(I4,1X),6(ES25.16E3,1X))')ix,mode,nlimited,dx,state(1,0),rho,state(5,0),exact,error
     enddo
  enddo
end program
