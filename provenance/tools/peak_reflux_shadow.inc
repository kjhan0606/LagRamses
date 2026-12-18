  integer,save::seen(8:15)=0
  integer(8),save::faces(8:15)=0,changes(8:15)=0
  real(dp),save::peak(8:15)=0,smallest(8:15)=1
  integer::lev,l,grid,d,edge,s,nb,i,j,k,child,cell,q(3)
  real(dp)::coarse(18),fine(18),limited(18),theta,cfl,parent_dt
  ! This probe is read-only. It runs after the actual unsplit flux calculation.
  call unsplit(uin,gravin,flux,tmp,dx,dy,dz,dt,ngrid,uouter)
  lev=nint(-log(dx)/log(2.d0))
  if(lev<8.or.lev>15.or.dx/=2.d0**(-lev).or.dx/=dy.or.dx/=dz)error stop 'wrong geometry'
  if(lev==8)return
  if(nstep_coarse/=0.or.nvar/=18.or.pressure_fix.or.nener/=0.or.abs(gamma-5.d0/3)>1.d-13)error stop 'wrong state'
  parent_dt=dtnew(lev-1)
  if(dt/=parent_dt.or.dt/=dtnew(lev))error stop 'need synchronized steps'
  do l=1,ngrid
     grid=active(lev)%igrid(seen(lev)+l)
     do d=1,3
     do edge=1,2
        if(morton_nbor_grid(grid,lev,2*d-2+edge)/=0)cycle
        nb=morton_nbor_cell(grid,lev,2*d-2+edge)
        if(nb<=0)error stop 'missing parent cell'
        if(son(nb)/=0)error stop 'coarse receiver refined'
        coarse=kick(uold(nb,1:18),f(nb,1:3),parent_dt)
        s=3-2*edge
        do k=1,2
        do j=1,2
        do i=1,2
           q=[i,j,k]
           if(q(d)/=edge)cycle
           child=i+2*(j-1)+4*(k-1)
           cell=ICELL_OF(grid,child)
           if(son(cell)/=0)error stop 'two-level jump'
           if(any(uold(cell,1:4)/=uin(l,i,j,k,1:4)))error stop 'grid batch mismatch'
           if(any(f(cell,1:3)/=gravin(l,i,j,k,1:3)))error stop 'force mismatch'
           fine=kick(uold(cell,1:18),f(cell,1:3),dt)
           q(d)=2*edge-1
           call interface_flux(coarse,fine,s,d,parent_dt/(2*dx),dt/dx,flux(l,q(1),q(2),q(3),:,d),limited,theta,cfl)
           faces(lev)=faces(lev)+1
           if(theta<1.d0)changes(lev)=changes(lev)+1
           peak(lev)=max(peak(lev),cfl)
           smallest(lev)=min(smallest(lev),theta)
        enddo
        enddo
        enddo
     enddo
     enddo
  enddo
  seen(lev)=seen(lev)+ngrid
  if(seen(lev)>active(lev)%ngrid)error stop 'excess grids'
  if(seen(lev)==active(lev)%ngrid)then
     write(*,'(A,5(1X,I0),3(1X,ES25.16E3))') 'PEAK_REFLUX',myid,lev,seen(lev),faces(lev),changes(lev), &
          peak(lev),smallest(lev),dt
  endif
end subroutine peak_unsplit
