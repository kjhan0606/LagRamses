! Private L12 diagnostic. Neither the mesh nor the simulation state is modified.
subroutine g451_well_clock(lev,phase)
  use iso_fortran_env, only: int8, int64
  use amr_commons, only: myid, ncoarse, nstep_coarse, numbl, headl, next, son, &
       t, aexp, dtnew, xg, nsubcycle
  use amr_parameters, only: dp, ndim, levelmin, nlevelmax
  use hydro_commons, only: uold
  use poisson_commons, only: f, phi
#include "amr_index.h"
  implicit none
  integer, intent(in) :: lev,phase
  integer, save :: epoch=-1, seen=0, origin(3), dims(3), total
  integer(int8), allocatable, save :: mask(:,:,:)
  real(dp), allocatable :: rows(:,:)
  character(len=64) :: filename
  integer :: fd, g, i, child, idx, base(3), xyz(3), key, n
  integer(int64) :: bytes
  if(lev/=12) return
  if(epoch>=0.and.nstep_coarse/=epoch) return
  if(ndim/=3.or.levelmin/=8.or.nlevelmax/=20.or.any(nsubcycle(8:19)/=1)) error stop 'well layout'
  if(phase/=seen+1.or.phase>2) error stop 'well phase order'
  if(phase==1)then
     open(newunit=fd,file='well_grid.txt',status='old',action='read')
     read(fd,*) epoch,origin,dims,total
     close(fd)
     if(epoch/=nstep_coarse.or.any(dims<1).or.any(dims>4096)) error stop 'well header'
     if(any(origin<0).or.any(origin+dims>4096)) error stop 'well extent'
     inquire(file='well_mask.bin',size=bytes)
     if(bytes/=product(int(dims,int64)).or.bytes>60000000.or.total<1) error stop 'well mask size'
     allocate(mask(0:dims(1)-1,0:dims(2)-1,0:dims(3)-1))
     open(newunit=fd,file='well_mask.bin',status='old',action='read',access='stream',form='unformatted')
     read(fd) mask
     close(fd)
     if(count(mask==1)/=total.or.any(mask<0).or.any(mask>1)) error stop 'well mask count'
  endif
  seen=phase
  write(filename,'("well_",I1,"_",I5.5,".bin")') phase,myid
  open(newunit=fd,file=filename,status='new',action='write',access='stream',form='unformatted')
  write(fd) real(epoch,dp),real(phase,dp),real(lev,dp),real(myid,dp),aexp,t,dtnew(lev),real(total,dp)
  allocate(rows(10,8192))
  n=0
  g=headl(myid,lev)
  do i=1,numbl(myid,lev)
     base=2*modulo(nint(xg(g,1:3)*2048._dp-0.5_dp),2048)-origin
     if(all(base>=-1).and.all(base<dims))then
        do child=1,8
           xyz=base+[ibits(child-1,0,1),ibits(child-1,1,1),ibits(child-1,2,1)]
           if(any(xyz<0).or.any(xyz>=dims))cycle
           if(mask(xyz(1),xyz(2),xyz(3))==0)cycle
           idx=ICELL_OF(g,child)
           if(son(idx)/=0)error stop 'well selection covers refined cell'
           key=(xyz(1)*dims(2)+xyz(2))*dims(3)+xyz(3)
           n=n+1
           rows(:,n)=[real(key,dp),phi(idx),f(idx,1:3),uold(idx,1:5)]
           if(n==size(rows,2))then
              write(fd) rows
              n=0
           endif
        enddo
     endif
     g=next(g)
  enddo
  if(n>0)write(fd) rows(:,1:n)
  close(fd)
  if(phase==2)deallocate(mask)
end subroutine g451_well_clock
