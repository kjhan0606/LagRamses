! Uniform pressure and velocity. A density contact enters cell 1 from upstream.
program peak_contact
  use amr_parameters
  use hydro_parameters
  use ieee_arithmetic
  implicit none
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar)::uin
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,ndim)::gravin
  real(dp),dimension(nvector,2,0:3,0:3,nvar,ndim)::uouter
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim)::flux
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,2,ndim)::tmp
  real(dp)::dt,dx,vel,acc,h,w,eth,dm,legacy,expected,centered,rho,final_p,final_e,err
  real(dp)::delta(5),exact(5)
  integer::s,sgn,i,it,ig
  if(ndim/=3.or.nvar/=18)error stop 'wrong build'
  gamma=5.d0/3.d0
  smallr=1.d-10
  smallc=1.d-10
  scheme='muscl'
  riemann='hllc'
  pressure_fix=.false.
  dx=1.d0
  eth=1.d-4/(gamma-1.d0)
  write(*,'(A)') 'slope sign force dt dm legacy_error analytic_error centered_error flux_error'
  do s=0,1
    slope_type=s
    do sgn=-1,1,2
      do ig=0,1
        do it=0,3
          dt=0.25d0/2**it
          vel=real(sgn,dp)
          acc=2.d0*sgn*ig
          h=0.5d0*dt*acc
          w=vel+h
          uin=0.d0
          gravin=0.d0
          gravin(:,:,:,:,1)=acc
          uouter=0.d0
          do i=iu1,iu2
             rho=merge(0.5d0,1.d0,sgn*(i-1)<0)
             uin(:,i,:,:,1)=rho
             uin(:,i,:,:,2)=rho*vel
             uin(:,i,:,:,5)=eth+0.5d0*rho*vel**2
          enddo
          call unsplit(uin,gravin,flux,tmp,dx,dx,dx,dt,1,uouter)
          delta=flux(1,1,1,1,1:5,1)-flux(1,2,1,1,1:5,1)
          dm=-0.5d0*abs(w)*dt/dx
          exact=dm*[1.d0,w,0.d0,0.d0,0.5d0*w*w]
          err=maxval(abs(delta-exact))
          rho=1.d0+delta(1)
          legacy=0.5d0*vel**2+delta(5)-0.5d0*(vel+delta(2))**2/rho
          expected=0.5d0*h*h*dm/(1.d0+dm)
          final_p=w+delta(2)+rho*h
          final_e=eth+0.5d0*w*w+delta(5)+h*(w+delta(2))+0.5d0*rho*h*h
          centered=final_e-0.5d0*final_p**2/rho-eth
          write(*,'(3(I3,1X),6(ES24.15E3,1X))') s,sgn,ig,dt,dm,legacy,expected,centered,err
          if(.not.all(ieee_is_finite([delta,legacy,centered,final_p])))error stop 'nonfinite'
          if(max(err,abs(legacy-expected),abs(centered),abs(final_p/rho-vel-2*h))>1.d-12)error stop 'contact'
          if(ig==1.and.it==0.and.eth+legacy>=0.d0)error stop 'missing failure'
        enddo
      enddo
    enddo
  enddo
end program peak_contact
