! Read the original gas state before removing the old half kick. Pair it
! with the new QUMOND potential at the same time and cell position.
subroutine iv_disc_account(ilevel,field_ready)
  use amr_commons, only: dp,active,xg,son,ncoarse,nstep_coarse,t,ncpu,levelmin,nlevelmax
  use hydro_commons, only: uold
  use poisson_commons, only: phi,f
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel
  logical,intent(in)::field_ready
  integer,parameter::n=128
  real(dp),parameter::dx=1d0/n,dr=30d0*4040d0*acos(-1d0)/648000d0/20d0
  integer::ig,grid,child,cell,ix,iy,iz,pos,k
  integer,save::next=0
  logical,save::saved=.false.
  real(dp),allocatable,save::mom(:,:),rho_last(:),phi_last(:)
  real(dp)::r,x,y,d,m(3),g(3),w(8),ring(5,7),vol
  if(ncpu/=1.or.levelmin/=7.or.nlevelmax/=7.or.ilevel/=7)error stop 'IV_DISC uniform mesh'
  if(next/=nstep_coarse.or.(field_ready.neqv.saved))error stop 'IV_DISC ordering'
  if(.not.allocated(mom))then
     allocate(mom(3,n**3),rho_last(n**3),phi_last(n**3))
     rho_last=0d0
     phi_last=0d0
  endif
  if(active(ilevel)%ngrid/=n**3/8)error stop 'IV_DISC cell count'
  w=0d0
  ring=0d0
  vol=dx**3
  do ig=1,active(ilevel)%ngrid
     grid=active(ilevel)%igrid(ig)
     do child=1,8
        cell=ICELL_OF(grid,child)
        ix=nint(n*xg(grid,1))+ibits(child-1,0,1)
        iy=nint(n*xg(grid,2))+ibits(child-1,1,1)
        iz=nint(n*xg(grid,3))+ibits(child-1,2,1)
        if(min(ix,iy,iz)<1.or.max(ix,iy,iz)>n.or.son(cell)/=0)error stop 'IV_DISC coordinates'
        pos=ix+n*((iy-1)+n*(iz-1))
        x=(ix-0.5d0)*dx-0.5d0
        y=(iy-0.5d0)*dx-0.5d0
        d=uold(cell,1)
        if(.not.field_ready)then
           m=uold(cell,2:4)
           mom(:,pos)=m
           w(1)=w(1)+d
           w(2)=w(2)+uold(cell,5)
           w(3)=w(3)+0.5d0*sum(m**2)/d
           w(4)=w(4)+x*m(2)-y*m(1)
        else
           m=mom(:,pos)
           g=f(cell,1:3)
           w(5)=w(5)+sum(m*g)
           w(6)=w(6)+d*(x*g(2)-y*g(1))
           if(next>0)then
              w(7)=w(7)-0.5d0*(phi(cell)+phi_last(pos))*(d-rho_last(pos))
              w(8)=w(8)-0.5d0*(phi(cell)-phi_last(pos))*(d-rho_last(pos))
           endif
           rho_last(pos)=d
           phi_last(pos)=phi(cell)
           r=sqrt(x*x+y*y)
           k=nint(r/dr)-3
           if(k<1.or.k>7)cycle
           if(abs(r-dr*(k+3))>=0.5d0*dx)cycle
           ring(1,k)=ring(1,k)+d
           ring(2,k)=ring(2,k)+(x*m(1)+y*m(2))/r
           ring(3,k)=ring(3,k)+(x*m(2)-y*m(1))/r
           ring(4,k)=ring(4,k)+m(3)
           ring(5,k)=ring(5,k)-d*(x*g(1)+y*g(2))/r
        endif
     enddo
  enddo
  if(field_ready)then
     write(*,'(A,I6,5ES27.17E3)')'IV_WORK ',next,t,w(5:8)*vol
     do k=1,7
        write(*,'(A,2I6,5ES27.17E3)')'IV_RING ',next,k,ring(:,k)*vol
     enddo
     next=next+1
  else
     write(*,'(A,I6,5ES27.17E3)')'IV_GAS ',next,t,w(1:4)*vol
  endif
  saved=.not.field_ready
end subroutine iv_disc_account
