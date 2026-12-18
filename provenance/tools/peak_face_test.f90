! Cold gas with u=x, unit density, constant pressure, no gravity or cooling.
program peak_face_test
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
  real(dp)::left(5),right(5),fl(5),fr(5),llf(5),high(5),face(5),a,theta,dl(5),dr(5),err
  integer::s,i,it,ix,j
  gamma=5.d0/3.d0
  smallr=1.d-10
  smallc=1.d-10
  scheme='muscl'
  riemann='hllc'
  pressure_fix=.false.
  eth=1.d-4
  gravin=0.d0
  uouter=0.d0
  write(*,'(A)') 'slope ix it dx dt rho thermal predicted_minmod continuum_point theta limited pair_error'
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
        ! Positive-x face. The other face follows by reflection.
        left=[1.d0,0.d0,0.d0,0.d0,eth]
        right=[1.d0,dx,0.d0,0.d0,eth+0.5d0*dx**2]
        fl=euler(left)
        fr=euler(right)
        a=dx+sqrt(gamma*(gamma-1.d0)*eth)
        if(6*dt*a/dx>=1.d0)error stop 'test CFL'
        llf=(fl+fr-a*(right-left))*0.5d0*dt/dx
        high=flux(1,2,1,1,1:5,1)
        theta=1.d0
        do j=0,50
           face=llf+theta*(high-llf)
           dl=6*(dt/dx*fl-face)
           dr=6*(face-dt/dx*fr)
           if(valid(left+dl).and.valid(right+dr))exit
           theta=theta*0.5d0
        enddo
        if(j>50)error stop 'no admissible face'
        err=maxval(abs(dl+dr-6*dt/dx*(fl-fr)))
        if(err>1.d-13.or.eth-2*face(5)<=0.d0.or.1.d0-2*face(1)<=0.d0)error stop 'balance'
        write(*,'(3(I3,1X),9(ES24.15E3,1X))')s,ix,it,dx,dt,rho,thermal,pred,exact,theta,eth-2*face(5),err
        if(.not.all(ieee_is_finite(delta)).or.rho<=0.or.maxval(abs(delta(2:4)))>1.d-12)error stop 'state'
        if(s==1.and.ix<=4.and.abs(thermal-pred)>1.d-12)error stop 'flux'
        if(s==1.and.ix==0.and.thermal>=0.d0)error stop 'missing failure'
      enddo
    enddo
  enddo
contains
  logical function valid(u)
    real(dp),intent(in)::u(5)
    valid=all(ieee_is_finite(u)).and.u(1)>0.d0.and.2*u(1)*u(5)>sum(u(2:4)**2)
  end function
  function euler(u) result(f)
    real(dp),intent(in)::u(5)
    real(dp)::f(5),p
    p=(gamma-1.d0)*(u(5)-0.5d0*sum(u(2:4)**2)/u(1))
    f=u*u(2)/u(1)
    f(2)=f(2)+p
    f(5)=f(5)+p*u(2)/u(1)
  end function
end program peak_face_test
