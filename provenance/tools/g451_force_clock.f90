! Read selected native leaves at the two sides of the ordinary gravity update.
! The private build calls this before the old half kick is removed and after
! the new half kick is added, before advancing the hydro state.
subroutine g451_force_clock(lev,phase)
  use amr_commons, only: myid, ncoarse, nstep_coarse, numbl, headl, next, son, &
       t, aexp, dtnew, xg, nsubcycle
  use amr_parameters, only: dp, i8b, ndim, levelmin, nlevelmax
  use hydro_commons, only: uold
  use poisson_commons, only: f,phi
#include "amr_index.h"
  implicit none
  integer, intent(in) :: lev,phase
  integer, save :: epoch=-1,seen(2,20)=0
  logical, save :: init=.false.
  character(len=64) :: filename
  integer :: fd,n,k,g,i,idx,child,lo,hi,mid,nn,level
  integer(i8b), allocatable :: keys(:)
  integer(i8b) :: key,first,last,side,base(3)
  if (ndim/=3.or.levelmin/=8.or.nlevelmax/=20.or.any(nsubcycle(8:19)/=1)) error stop 'force clock layout'
  if (epoch>=0.and.nstep_coarse/=epoch) return
  open(newunit=fd,file='clock_cells.txt',status='old',action='read')
  read(fd,*) epoch,n
  if (n<1.or.n>100000.or.epoch/=nstep_coarse) error stop 'force clock input'
  allocate(keys(n))
  nn=0
  do k=1,n
     read(fd,*) level,key
     if(level/=lev)cycle
     nn=nn+1
     keys(nn)=key
     if(nn>1)then
        if(keys(nn-1)>=key) error stop 'force clock order'
     endif
  enddo
  close(fd)
  if(nn==0)return
  if(seen(phase,lev)/=0) error stop 'force clock repeated'
  seen(phase,lev)=1
  write(filename,'("clock_",I5.5,".txt")') myid
  if(.not.init)then
     open(newunit=fd,file=filename,status='new',action='write')
     init=.true.
  else
     open(newunit=fd,file=filename,status='old',position='append',action='write')
  endif
  side=2_i8b**(lev-1)
  g=headl(myid,lev)
  do i=1,numbl(myid,lev)
     base=modulo(nint(xg(g,1:3)*real(side,dp)-0.5_dp,kind=i8b),side)
     first=8_i8b*((base(1)*side+base(2))*side+base(3))
     last=first+7_i8b
     if(first<=keys(nn).and.last>=keys(1))then
        lo=1
        hi=nn+1
        do while(lo<hi)
           mid=(lo+hi)/2
           if(keys(mid)<first)then
              lo=mid+1
           else
              hi=mid
           endif
        enddo
        do k=lo,nn
           if(keys(k)>last)exit
           child=1+int(keys(k)-first)
           idx=ICELL_OF(g,child)
           if(son(idx)/=0)error stop 'force clock requested a covered cell'
           if(phase==2)then
              write(fd,'(4(I0,1X),12(ES26.17E3,1X))') epoch,phase,lev,keys(k),aexp,t,dtnew(lev),&
                   f(idx,1:3),uold(idx,1:5),phi(idx)
           else
              ! rho_fine has already used phi for the refinement flag.
              write(fd,'(4(I0,1X),11(ES26.17E3,1X))') epoch,phase,lev,keys(k),aexp,t,dtnew(lev),&
                   f(idx,1:3),uold(idx,1:5)
           endif
        enddo
     endif
     g=next(g)
  enddo
  close(fd)
end subroutine g451_force_clock
