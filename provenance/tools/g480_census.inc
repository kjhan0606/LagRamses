! At the first update_time of a coarse step, active lists have been split
! down the hierarchy and the upward merge has not begun. Ignore ghost grids.
subroutine rar_g480_census
  use amr_commons
  use pm_commons
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  include 'mpif.h'
  integer :: l,k,g,p,j,b,ierr
  integer(kind=8) :: bins(8:12,8:12),counts(8:12,8:12),bad,errors
  logical,allocatable :: visited(:)
  if(hydro.or.levelmin/=8.or.nlevelmax>12)error stop 'G480 one-fluid census only'
  allocate(visited(size(idp)))
  visited=.false.
  bins=0_8
  bad=0_8
  do l=levelmin,nlevelmax
     do k=1,active(l)%ngrid
        g=active(l)%igrid(k)
        p=headp(g)
        do j=1,numbp(g)
           if(p<1.or.p>size(idp))then
              bad=bad+1
              exit
           endif
           if(visited(p).or.idp(p)<=0.or..not.all(ieee_is_finite(xp(p,1:3))).or. &
                .not.all(ieee_is_finite(vp(p,1:3))))bad=bad+1
           visited(p)=.true.
           do b=8,nlevelmax
              if(mp(p)==0.5d0**(3*b))then
                 bins(b,l)=bins(b,l)+1
                 exit
              endif
           enddo
           if(b>nlevelmax)bad=bad+1
           p=nextp(p)
        enddo
     enddo
  enddo
  deallocate(visited)
  call MPI_ALLREDUCE(bad,errors,1,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ierr)
  call MPI_ALLREDUCE(bins,counts,size(bins),MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ierr)
  if(myid==1)then
     do l=8,nlevelmax
        write(*,'(A,2(1X,I0),1X,ES24.16,6(1X,I0))') 'G480_CENSUS',nstep_coarse,l,aexp,counts(:,l),errors
     enddo
  endif
  if(errors/=0)error stop 'invalid active particle list'
end subroutine rar_g480_census
