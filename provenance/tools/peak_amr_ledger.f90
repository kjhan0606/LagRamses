! Single synchronized step. Reconstruct the update by receiver before gravity work.
module peak_ledger
  use amr_commons
  use hydro_commons
  use poisson_commons, only: f
  use morton_hash, only: morton_nbor_grid,morton_nbor_cell
  use peak_face_kernel, only: kick,internal,limit_face
  use peak_reflux, only: interface_flux
  use ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  private
  public :: ledger_faces,ledger_check
  real(dp),allocatable :: delta(:,:,:),scale_abs(:,:,:)
  integer,allocatable :: incoming(:,:)
  integer :: seen=0,sender,owner,changed=0,nfine=0
  real(dp) :: peak=0
contains
  function coords(g,b,lev) result(pos)
    integer :: g,b,lev,pos(3)
    pos=nint(xg(g,1:3)*2**lev)-1+[ibits(b-1,0,1),ibits(b-1,1,1),ibits(b-1,2,1)]
  end function

  subroutine ledger_faces(lev,dt,dx,ngrid,flux,uin)
    integer :: lev,ngrid
    real(dp) :: dt,dx,flux(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:nvar,1:ndim)
    real(dp) :: uin(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)
    integer :: l,g,d,h,t,b,c,other,nb,adj(6),q(3),p(3),s,r,pos(3),a,n
    real(dp) :: left(18),right(18),high(18),low(18),limited(18),theta,cfl
    character(64) :: path
    if(nstep_coarse/=0.or.nvar/=18.or.pressure_fix.or.nener/=0.or.abs(gamma-5.d0/3)>1.d-13)error stop 'state'
    if(lev<8.or.lev>14.or.dt/=dtnew(8).or.dx/=2.d0**(-lev))error stop 'geometry'
    if(seen==0)then
       n=active(lev)%ngrid
       allocate(delta(18,8,n),scale_abs(18,8,n),incoming(8,n))
       delta=0;scale_abs=0;incoming=0
       write(path,'("sent.",I2.2,".",I2.2)')lev,myid
       open(newunit=sender,file=path,form='unformatted',access='stream',status='new')
       write(path,'("owner.",I2.2,".",I2.2)')lev,myid
       open(newunit=owner,file=path,form='unformatted',access='stream',status='new')
    endif
    do l=1,ngrid
       a=seen+l
       g=active(lev)%igrid(a)
       do h=1,6
          adj(h)=morton_nbor_grid(g,lev,h)
       enddo
       do b=1,8
          c=ICELL_OF(g,b)
          if(son(c)/=0)cycle
          p=1+[ibits(b-1,0,1),ibits(b-1,1,1),ibits(b-1,2,1)]
          if(any(uin(l,p(1),p(2),p(3),1:4)/=uold(c,1:4)))error stop 'grid order'
          left=kick(uold(c,:),f(c,1:3),dt)
          do h=1,6
             d=(h+1)/2
             s=2*mod(h,2)-1
             t=2**(d-1)
             q=p
             if(s==-1)q(d)=q(d)+1
             r=g
             if(p(d)==2-mod(h,2))r=adj(h)
             high=flux(l,q(1),q(2),q(3),:,d)
             if(r==0)then
                if(lev==8)error stop 'missing periodic grid'
                nb=morton_nbor_cell(g,lev,h)
                if(nb<=0)error stop 'missing coarse neighbour'
                if(son(nb)/=0.or.dt/=dtnew(lev-1))error stop 'coarse state'
                right=kick(uold(nb,:),f(nb,1:3),dt)
                call interface_flux(right,left,s,d,dt/(2*dx),dt/dx,high,limited,theta,cfl)
                pos=coords(g,b,lev)
                pos(d)=modulo(pos(d)-s,2**lev)
                pos=pos/2
                if(any(pos/=coords(IGRID_OF(nb),ICHILD_OF(nb),lev-1)))error stop 'coarse address'
                write(sender)pos,h,right,limited
                nfine=nfine+1
             else
                other=ieor(b-1,t)+1
                nb=ICELL_OF(r,other)
                if(son(nb)/=0)then
                   incoming(b,a)=incoming(b,a)+4
                   cycle
                endif
                right=kick(uold(nb,:),f(nb,1:3),dt)
                if(r==g.and.s==1)cycle ! internal leaf pair already counted
                if(s==1)then
                   call limit_face(right,left,d,dt/dx,high,low,limited,theta,cfl)
                else
                   call limit_face(left,right,d,dt/dx,high,low,limited,theta,cfl)
                endif
                if(r==g)then
                   delta(:,other,a)=delta(:,other,a)-s*limited
                   scale_abs(:,other,a)=scale_abs(:,other,a)+abs(limited)
                endif
             endif
             peak=max(peak,cfl)
             if(theta<1.d0)changed=changed+1
             flux(l,q(1),q(2),q(3),:,d)=limited
             delta(:,b,a)=delta(:,b,a)+s*limited
             scale_abs(:,b,a)=scale_abs(:,b,a)+abs(limited)
          enddo
       enddo
    enddo
    seen=seen+ngrid
  end subroutine

  subroutine ledger_check(lev)
    integer :: lev,i,b,c,g,n
    real(dp) :: residual(18),bound(18),state(18),mins(3)
    character(64) :: path
    if(seen/=active(lev)%ngrid)error stop 'incomplete level'
    if(seen==0)then
       if(allocated(delta))error stop 'stale ledger'
       write(path,'("sent.",I2.2,".",I2.2)')lev,myid
       open(newunit=sender,file=path,form='unformatted',access='stream',status='new')
       close(sender)
       write(path,'("owner.",I2.2,".",I2.2)')lev,myid
       open(newunit=owner,file=path,form='unformatted',access='stream',status='new')
       close(owner)
       write(*,'(A,2(1X,I0))')'AMR_EMPTY',myid,lev
       return
    endif
    mins=huge(1.d0);n=0
    do i=1,seen
       g=active(lev)%igrid(i)
       do b=1,8
          c=ICELL_OF(g,b)
          if(son(c)/=0)cycle
          state=kick(uold(c,:),f(c,1:3),dtnew(lev))
          residual=(unew(c,:)-uold(c,:))-delta(:,b,i)
          bound=abs(uold(c,:))+scale_abs(:,b,i)
          if(.not.all(ieee_is_finite([residual,bound,state])))error stop 'invalid ledger'
          if(incoming(b,i)>0)then
             write(owner)coords(g,b,lev),incoming(b,i),state,residual,bound
          else
             if(any(abs(residual)>64*epsilon(1.d0)*bound))error stop 'local flux mismatch'
          endif
          state=state+(unew(c,:)-uold(c,:))
          mins=min(mins,[state(1),internal(state),minval(state(6:18))])
          n=n+1
       enddo
    enddo
    if(mins(1)<=0.or.mins(2)<=0.or.mins(3)<0)error stop 'invalid predicted leaf'
    close(sender);close(owner)
    write(*,'(A,5(1X,I0),4(1X,ES25.16E3))')'AMR_LEDGER',myid,lev,n,nfine,changed,peak,mins
    deallocate(delta,scale_abs,incoming)
    seen=0;changed=0;nfine=0;peak=0
  end subroutine
end module
