  ! Single thread, fixed level, periodic. Count each physical face at its right cell.
  integer :: i,j,k,d,l,p(3),q(3),v,side
  integer(8),save :: grids=0, changed=0, balance(2,19,3)=0
  integer(8) :: bits
  real(dp),save :: raw(nvector,0:3,0:3,0:3,18),peak=0
  real(dp) :: left(18),right(18),low(18),limited(18),theta,cfl
  if(nvar/=18.or.slope_type/=1.or.scheme/='muscl'.or.riemann/='hllc'.or.pressure_fix)error stop 'scheme'
  if(levelmin/=8.or.nlevelmax/=8.or.dx/=dy.or.dx/=dz.or.abs(gamma-5.d0/3)>1.d-14)error stop 'mesh or EOS'
  raw(:ngrid,:,:,:,:)=uin(:ngrid,0:3,0:3,0:3,:)
  call unsplit(uin,gravin,flux,tmp,dx,dy,dz,dt,ngrid,uouter)
  do d=1,3
  do k=1,merge(3,2,d==3)
  do j=1,merge(3,2,d==2)
  do i=1,merge(3,2,d==1)
     q=[i,j,k]
     p=q
     p(d)=p(d)-1
     side=q(d)-2
     do l=1,ngrid
        left=kick(raw(l,p(1),p(2),p(3),:),gravin(l,p(1),p(2),p(3),:),dt)
        right=kick(raw(l,i,j,k,:),gravin(l,i,j,k,:),dt)
        call limit_face(left,right,d,dt/dx,flux(l,i,j,k,:,d),low,limited,theta,cfl)
        flux(l,i,j,k,:,d)=limited
        peak=max(peak,cfl)
        if(side/=1.and.theta<1.d0)changed=changed+1
        ! Signed sums of both words of each boundary flux and theta.
        ! A nonzero global sum detects inconsistent copies. Zero is necessary only.
        if(side/=0)then
           do v=1,19
              bits=transfer(theta,bits)
              if(v<=18)bits=transfer(limited(v),bits)
              balance(1,v,d)=balance(1,v,d)+side*ibits(bits,0,32)
              balance(2,v,d)=balance(2,v,d)+side*ibits(bits,32,32)
           enddo
        endif
     enddo
  enddo
  enddo
  enddo
  enddo
  grids=grids+ngrid
  if(grids>active(8)%ngrid)error stop 'grid accounting'
  if(grids==active(8)%ngrid)then
     write(*,'(A,4(1X,I0),1X,ES26.17E3,114(1X,I0))') 'PEAK_LIMIT',myid,nstep_coarse,grids,changed,peak,balance
     grids=0
     changed=0
     peak=0
     balance=0
  endif
end subroutine peak_unsplit
