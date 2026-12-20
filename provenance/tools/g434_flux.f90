program g434_flux
  use amr_parameters
  use hydro_parameters
  use ieee_arithmetic
  implicit none
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar)::uin
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,ndim)::gravin
  real(dp),dimension(nvector,2,0:3,0:3,nvar,ndim)::uouter
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim)::flux
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2,2,ndim)::tmp
  real(dp)::dt,dx,e0,e1,u(5),ref(5),after(5),du(5),rate,err
  integer::s,split,g,i,j,k
  if(nvar/=18.or.ndim/=3.or.iu1/=-1.or.iu2/=4)error stop 'layout'
  gamma=5.d0/3.d0
  smallr=1.d-10
  smallc=1.d-10
  scheme='muscl'
  riemann='hllc'
  pressure_fix=.false.
  dx=1.d0/4096
  uouter=0.d0
  uin=0.d0
  gravin=0.d0
  open(21,file="stencil.dat",status="old",action="read")
  do k=ku1,ku2
     do j=ju1,ju2
        do i=iu1,iu2
           read(21,*) uin(1,i,j,k,:),gravin(1,i,j,k,:)
        enddo
     enddo
  enddo
  close(21)
  open(21,file="target.dat",status="old",action="read")
  read(21,*)u
  read(21,*)ref
  close(21)
  if(any(abs(u-uin(1,1,1,1,1:5))>1.d-10*abs(u)))error stop 'initial'
  e0=u(5)-.5d0*sum(u(2:4)**2)/u(1)
  write(*,'(A)')'predictor slope subdivisions dt e_old e_transport loss_rate loss_rate_over_e0 abs_rel_state_error'
  do g=1,0,-1
     if(g==0)gravin=0.d0
     do s=2,0,-1
        slope_type=s
        do split=0,4
           dt=.085d0/(2**split)
           call unsplit(uin,gravin,flux,tmp,dx,dx,dx,dt,1,uouter)
           du=flux(1,1,1,1,1:5,1)-flux(1,2,1,1,1:5,1) &
             +flux(1,1,1,1,1:5,2)-flux(1,1,2,1,1:5,2) &
             +flux(1,1,1,1,1:5,3)-flux(1,1,1,2,1:5,3)
           after=u+du
           if(.not.all(ieee_is_finite(after)).or.after(1)<=0)error stop 'invalid flux'
           e1=after(5)-.5d0*sum(after(2:4)**2)/after(1)
           rate=(e0-e1)/dt
           err=maxval(abs(after-ref)/abs(ref))
           write(*,'(3(I3,1X),6(ES24.15E3,1X))')g,s,2**split,dt,e0,e1,rate,rate/e0,err
           if(g==1.and.s==2.and.split==0.and.err>1.d-10)error stop 'different update'
        enddo
     enddo
  enddo
end program
