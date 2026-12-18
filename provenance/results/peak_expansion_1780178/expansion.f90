! Cold gas with u=x, unit density, constant pressure, no gravity or cooling.
program peak_expansion
  use amr_parameters
  use hydro_parameters
  use ieee_arithmetic
  implicit none
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar)::uin
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,ndim)::gravin
  real(dp),dimension(nvector,2,0:3,0:3,nvar,ndim)::uouter
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim)::flux
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,2,ndim)::tmp
  real(dp)::dt,dx,eth,delta(5),rho,thermal,pred,exact,c,velocity
  integer::s,i,it,ix
  gamma=5.d0/3.d0
  smallr=1.d-10
  smallc=1.d-10
  scheme='muscl'
  riemann='hllc'
  pressure_fix=.false.
  eth=1.d-4
  gravin=0.d0
  uouter=0.d0
  write(*,'(A)') 'slope ix it dx dt rho thermal predicted_minmod continuum_point'
  do s=0,1
    slope_type=s
    do ix=0,5
      dx=1.d0/2**ix
      do it=0,4
        dt=0.02d0/2**it
        uin=0.d0
        do i=iu1,iu2
           velocity=(i-1)*dx
           uin(:,i,:,:,1)=1.d0
           uin(:,i,:,:,2)=velocity
           uin(:,i,:,:,5)=eth+0.5d0*velocity**2
        enddo
        call unsplit(uin,gravin,flux,tmp,dx,dx,dx,dt,1,uouter)
        delta=flux(1,1,1,1,1:5,1)-flux(1,2,1,1,1:5,1)
        rho=1.d0+delta(1)
        thermal=eth+delta(5)-0.5d0*sum(delta(2:4)**2)/rho
        c=dt
        ! Both reconstructed states move outwards supersonically for ix<=4.
        pred=eth-c*(gamma*eth*(1.d0-0.5d0*gamma*c)+dx**2*(1.d0-0.5d0*c)/8.d0)
        exact=eth/(1.d0+dt)**gamma
        write(*,'(3(I3,1X),6(ES24.15E3,1X))')s,ix,it,dx,dt,rho,thermal,pred,exact
        if(.not.all(ieee_is_finite(delta)).or.rho<=0.or.maxval(abs(delta(2:4)))>1.d-12)error stop 'state'
        if(s==1.and.ix<=4.and.abs(thermal-pred)>1.d-12)error stop 'flux'
        if(s==1.and.ix==0.and.thermal>=0.d0)error stop 'missing failure'
      enddo
    enddo
  enddo
end program peak_expansion
