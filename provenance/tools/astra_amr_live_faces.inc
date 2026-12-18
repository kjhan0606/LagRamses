  subroutine live_faces(lev,n,grids,raw,acc,covered,flux)
    integer :: lev,n,grids(nvector)
    real(dp) :: raw(nvector,0:3,0:3,0:3,18),acc(nvector,iu1:iu2,ju1:ju2,ku1:ku2,3)
    logical :: covered(nvector,iu1:iu2,ju1:ju2,ku1:ku2)
    real(dp) :: flux(nvector,if1:if2,jf1:jf2,kf1:kf2,18,3)
    integer :: l,g,d,i,j,k,p(3),q(3),edge,h,b,s,t(3),c,cf(6),idx
    real(dp) :: a(18),z(18),high(18),low(18),limited(18),theta,cfl,dt,lam
    if(lev<8.or.lev>14.or.dtnew(lev)/=dtnew(14))error stop 'asynchronous'
    dt=dtnew(lev)
    lam=dt*2**lev
    do l=1,n
       g=grids(l)
       cf=0
       do h=1,6
          if(morton_nbor_grid(g,lev,h)/=0)cycle
          if(lev==8.or.dt/=dtnew(max(8,lev-1)))error stop 'coarse step'
          cf(h)=morton_nbor_cell(g,lev,h)
          if(cf(h)<=0)error stop 'no receiver'
          if(son(cf(h))/=0)error stop 'covered coarse'
       enddo
       do d=1,3
       do k=1,merge(3,2,d==3)
       do j=1,merge(3,2,d==2)
       do i=1,merge(3,2,d==1)
          q=[i,j,k]
          p=q
          p(d)=p(d)-1
          b=0
          edge=merge(1,2,q(d)==1)
          if(q(d)/=2)b=cf(2*d-2+edge)
          if(covered(l,i,j,k).or.covered(l,p(1),p(2),p(3)))then
             if(b/=0.or.any(flux(l,i,j,k,:,d)/=0))error stop 'refined face'
             cycle
          endif
          high=flux(l,i,j,k,:,d)
          if(b/=0)then
             s=3-2*edge
             t=q
             t(d)=edge
             c=ICELL_OF(g,t(1)+2*(t(2)-1)+4*(t(3)-1))
             a=kick(uold(b,:),f(b,:),dt)
             z=kick(uold(c,:),f(c,:),dt)
             call interface_flux(a,z,s,d,lam/2,lam,high,limited,theta,cfl)
             counts(1,lev)=counts(1,lev)+1
             if(theta<1)counts(2,lev)=counts(2,lev)+1
             if(lev==14.and.myid==src.and.all(pick==[g,d,edge]).and.sum(t)==2+edge)then
                if(b/=ghost.or.receiver(14)/=0)error stop 'control identity'
                receiver(14)=c
                call limit_face(merge(a,z,s==1),merge(z,a,s==1),d,lam,high,low,limited,theta,cfl)
                limited=low
                counts(5,lev)=counts(5,lev)+1
                write(unit,*)'face',xyz(c,14),d,s,xyz(b,13)
                write(unit,*)'high',high
                write(unit,*)'forced',limited
                write(unit,*)'ghostkick',a
                write(unit,*)'finekick',z
             endif
             if(lev==14)then
                if(all(xyz(b,13)==target))cross=cross-s*limited/8
             endif
          else
             a=kick(raw(l,p(1),p(2),p(3),:),acc(l,p(1),p(2),p(3),:),dt)
             z=kick(raw(l,i,j,k,:),acc(l,i,j,k,:),dt)
             call limit_face(a,z,d,lam,high,low,limited,theta,cfl)
             if(q(d)/=3)then
                counts(3,lev)=counts(3,lev)+1
                if(theta<1)counts(4,lev)=counts(4,lev)+1
             endif
          endif
          flux(l,i,j,k,:,d)=limited
          peak(lev)=max(peak(lev),cfl)
       enddo
       enddo
       enddo
       enddo
       if(lev<13)cycle
       c=receiver(lev)
       if(c<=0)cycle
       if(IGRID_OF(c)/=g)cycle
       idx=ICHILD_OF(c)-1
       p=1+[ibits(idx,0,1),ibits(idx,1,1),ibits(idx,2,1)]
       do d=1,3
          q=p
          q(d)=q(d)+1
          local(:,lev)=local(:,lev)+flux(l,p(1),p(2),p(3),:,d)-flux(l,q(1),q(2),q(3),:,d)
       enddo
    enddo
  end subroutine
