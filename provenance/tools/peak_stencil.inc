  real(dp),save::trial(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar)
  real(dp),save::force(nvector,iu1:iu2,ju1:ju2,ku1:ku2,ndim)
  real(dp),save::outer(nvector,2,0:3,0:3,nvar,ndim)
  real(dp)::v(5),p(5),h(3),e0,e1,tstep,delta(5,3),heat(3),du(5)
  integer::i,j,k,l,s,it,d
  if(myid==4.and.nstep_coarse==9)then
    if(slope_type/=1.or.scheme/='muscl'.or.riemann/='hllc')error stop 'wrong reconstruction'
    do k=1,2
    do j=1,2
    do i=1,2
    do l=1,ngrid
       v=uin(l,i,j,k,1:5)
       if(any(v/=uold(1063558,1:5)))cycle
       e0=v(5)-0.5d0*sum(v(2:4)**2)/v(1)
       if(abs(e0-1.9657130479165512d-14)>1d-22)error stop 'wrong target'
       force=0d0
       force(1,:,:,:,:)=gravin(l,:,:,:,:)
       outer=0d0
       do s=0,1
          slope_type=s
          do it=0,4
             tstep=dt/2**it
             trial=0d0
             trial(1,:,:,:,:)=uin(l,:,:,:,:)
             call unsplit(trial,force,flux,tmp,dx,dy,dz,tstep,1,outer)
             delta(:,1)=flux(1,i,j,k,1:5,1)-flux(1,i+1,j,k,1:5,1)
             delta(:,2)=flux(1,i,j,k,1:5,2)-flux(1,i,j+1,k,1:5,2)
             delta(:,3)=flux(1,i,j,k,1:5,3)-flux(1,i,j,k+1,1:5,3)
             h=0.5d0*tstep*force(1,i,j,k,:)
             p=v
             p(5)=v(5)+dot_product(h,v(2:4)+0.5d0*v(1)*h)
             p(2:4)=v(2:4)+v(1)*h
             do d=1,3
                du=delta(:,d)
                heat(d)=du(5)-dot_product(du(2:4),p(2:4)/p(1))+0.5d0*du(1)*sum((p(2:4)/p(1))**2)
             enddo
             p=p+sum(delta,dim=2)
             e1=p(5)-0.5d0*sum(p(2:4)**2)/p(1)
             write(*,'(A,2(1X,I0),7(1X,ES25.16E3))') 'PEAK_STENCIL',s,it,tstep,e0,e1,heat,e1-e0-sum(heat)
          enddo
       enddo
       slope_type=1
    enddo
    enddo
    enddo
    enddo
  endif
  call unsplit(uin,gravin,flux,tmp,dx,dy,dz,dt,ngrid,uouter)
end subroutine peak_unsplit
