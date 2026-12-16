subroutine rar_region_state()
  use amr_commons
  use hydro_commons
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  include 'mpif.h'
  character(len=8)::flag
  integer::ier,lev,j,k,i,gid,zone
  integer,parameter::low=-240,high=-40
  integer::ib
  real(dp)::hist(5,low:high,8:12,2),total_hist(5,low:high,8:12,2)
  real(dp)::vol,rho,thermal,region_tag,kinetic,part(10,2),both(10,2)
  call get_environment_variable('RAR_REGION_STATE',flag,status=ier)
  if(ier/=0.or.trim(flag)/='1')return
  if(nvar/=18.or.nener/=0.or.ndim/=3.or.ivar_refine/=18.or..not.cosmo) &
       error stop 'Unsupported regional state'
  if(levelmin/=8.or.nlevelmax/=12)error stop 'Unexpected histogram mesh'
  hist=0d0
  part=0d0
  do lev=levelmin,nlevelmax
     vol=(boxlen/dble(icoarse_max-icoarse_min+1)*0.5d0**lev)**3
     do j=1,twotondim
        do i=1,active(lev)%ngrid
           gid=active(lev)%igrid(i)
           k=ICELL_OF(gid,j)
           if(son(k)/=0)cycle
           rho=uold(k,1)
           region_tag=uold(k,18)
           kinetic=0.5d0*sum(uold(k,2:4)**2)/max(rho,smallr)
           thermal=uold(k,5)-kinetic
           zone=merge(2,1,region_tag>0.5d0*rho)
           if(.not.all(ieee_is_finite([rho,region_tag,kinetic,thermal])).or.rho<=0d0.or.thermal<=0d0)then
              part(10,zone)=part(10,zone)+1d0
              cycle
           endif
           ! Quarter-octaves in specific thermal energy. Include both tails.
           ib=max(low,min(high,floor(4d0*(log(thermal)-log(rho))/log(2d0))))
           hist(:,ib,lev,zone)=hist(:,ib,lev,zone)+[1d0,vol*rho,vol*thermal,vol*thermal**2/rho,vol*kinetic]
           part(1:9,zone)=part(1:9,zone)+[1d0,vol,vol*rho,vol*thermal,vol*kinetic, &
                vol*region_tag,vol*thermal**2/rho,vol*rho**2,vol*thermal*region_tag/rho]
        enddo
     enddo
  enddo
  call MPI_ALLREDUCE(part,both,20,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ier)
  if(ier/=MPI_SUCCESS)error stop 'Regional state reduction failed'
  call MPI_ALLREDUCE(hist,total_hist,size(hist),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ier)
  if(ier/=MPI_SUCCESS)error stop 'Thermal histogram reduction failed'
  if(myid==1)then
     do zone=1,2
        do lev=levelmin,nlevelmax
           do ib=low,high
              if(total_hist(1,ib,lev,zone)==0d0)cycle
              write(*,'(A,4(1X,I0),5(1X,ES24.16E3))') 'RAR_BINS_V1',nstep_coarse,zone,lev,ib,total_hist(:,ib,lev,zone)
           enddo
        enddo
     enddo
     do zone=1,2
        write(*,'(A,2(1X,I0),11(1X,ES24.16E3))') 'RAR_REGION_V1',nstep_coarse,zone,aexp,both(:,zone)
     enddo
  endif
end subroutine rar_region_state
