! CPU diagnostic only. Preserve the multigrid scratch fields overwritten by gradient_phi.
subroutine peak_mg_force(lev,ic,phase)
  use amr_commons
  use poisson_commons
  use ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  include 'mpif.h'
  integer :: lev,ic,phase,i,j,k,c,g,n,ier
  real(dp),save,allocatable :: ref(:,:),mid(:,:)
  real(dp) :: old(3,nvector,8),v(3),vals(4),totals(4),mx(2),maxima(2)
  if(lev/=14.or.ndim/=3.or.phase<0.or.phase>2)error stop 'MG probe phase'
  if(phase==0)allocate(ref(3,8*active(lev)%ngrid),mid(3,8*active(lev)%ngrid))
  vals=0; mx=0
  do g=1,active(lev)%ngrid,nvector
     n=min(nvector,active(lev)%ngrid-g+1)
     do j=1,8
        do i=1,n
           c=ICELL_OF(active(lev)%igrid(g+i-1),j)
           old(:,i,j)=f(c,1:3)
        end do
     end do
     call gradient_phi(lev,g,n,ic)
     do j=1,8
        do i=1,n
           c=ICELL_OF(active(lev)%igrid(g+i-1),j)
           v=f(c,1:3)
           f(c,1:3)=old(:,i,j)
           if(.not.all(ieee_is_finite(v)))error stop 'nonfinite MG gradient'
           k=8*(g+i-2)+j
           if(phase==0)ref(:,k)=v
           if(phase==1)mid(:,k)=v
           if(phase==2)then
              vals=vals+[1.d0,sum(v**2),sum((ref(:,k)-v)**2),sum((mid(:,k)-v)**2)]
              mx=max(mx,[sum(v**2),sum((ref(:,k)-v)**2)])
           end if
        end do
     end do
  end do
  if(phase/=2)return
  deallocate(ref,mid)
  call MPI_ALLREDUCE(vals,totals,4,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ier)
  call MPI_ALLREDUCE(mx,maxima,2,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ier)
  if(myid==1)write(*,'(A,6(1x,es24.16))')'PEAK_MG_FORCE',totals,maxima
end subroutine
