! Only linked into the small MPI fixture. The live state sees one unmodified
! thermal_feedback call. Replay the measured updates on a separate array.
subroutine replay_feedback(lev) bind(C,name='__wrap_thermal_feedback_')
  use iso_c_binding, only: c_int
  use amr_commons
  use hydro_commons, only: unew,nvar
  use ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  include 'mpif.h'
  integer(c_int) :: lev
  interface
     subroutine original(l) bind(C,name='__real_thermal_feedback_')
       use iso_c_binding, only: c_int
       integer(c_int) :: l
     end subroutine
  end interface
  integer :: n,rank,j,k,grid,c,idx,ierr,src,match,donor,local,number,gridkey(3),key(3)
  integer :: touched,remote,visited
  real(dp),allocatable :: delta(:,:),trial(:,:)
  real(dp) :: row(nvar)
  if(ndim/=3.or.lev>10)error stop 'unsupported replay mesh'
  if(.not.((ncpu==8.and.nvar==18).or.(ncpu==4.and.nvar==19)))error stop 'unsupported replay layout'
  if(numbtot(1,lev)==0)then
     call original(lev)
     return
  endif
  n=ncoarse+ngridmax*twotondim
  allocate(delta(n,nvar),trial(n,nvar))
  delta=0d0
  trial=0d0
  ! Store owned values on this level only. The fixture has no natural
  ! remote deposits. Reject one instead of misclassifying it as local.
  do rank=1,ncpu
     grid=headl(rank,lev)
     do k=1,numbl(rank,lev)
        do j=1,twotondim
           idx=ICELL_OF(grid,j)
           delta(idx,:)=unew(idx,:)
        enddo
        grid=next(grid)
     enddo
  enddo
  call original(lev)
  touched=0
  do rank=1,ncpu
     grid=headl(rank,lev)
     do k=1,numbl(rank,lev)
        do j=1,twotondim
           idx=ICELL_OF(grid,j)
           delta(idx,:)=unew(idx,:)-delta(idx,:)
           if(.not.all(ieee_is_finite(delta(idx,:))))error stop 'nonfinite delta'
           if(all(delta(idx,:)==0d0))cycle
           if(rank/=myid.or.son(idx)/=0)error stop 'unexpected ghost or covered deposit'
           touched=touched+1
        enddo
        grid=next(grid)
     enddo
  enddo
  ! Match the physical oct and child index without using the ordering of
  ! the native communication buffers. Periodic images share an oct key.
  remote=0
  do src=1,ncpu
     number=touched
     call MPI_BCAST(number,1,MPI_INTEGER,src-1,MPI_COMM_WORLD,ierr)
     if(ierr/=MPI_SUCCESS)error stop 'count broadcast'
     if(number==0)cycle
     grid=headl(myid,lev)
     j=0
     do k=1,number
        if(myid==src)then
           do
              j=j+1
              if(j>twotondim)then
                 grid=next(grid)
                 j=1
              endif
              if(grid<=0)error stop 'lost source'
              idx=ICELL_OF(grid,j)
              if(any(delta(idx,:)/=0d0))exit
           enddo
           gridkey=oct_key(grid)
           c=j
           row=delta(idx,:)
        endif
        call MPI_BCAST(gridkey,3,MPI_INTEGER,src-1,MPI_COMM_WORLD,ierr)
        if(ierr/=MPI_SUCCESS)error stop 'position broadcast'
        call MPI_BCAST(c,1,MPI_INTEGER,src-1,MPI_COMM_WORLD,ierr)
        if(ierr/=MPI_SUCCESS)error stop 'child broadcast'
        call MPI_BCAST(row,nvar,MPI_DOUBLE_PRECISION,src-1,MPI_COMM_WORLD,ierr)
        if(ierr/=MPI_SUCCESS)error stop 'row broadcast'
        local=ncpu+1
        match=0
        if(myid/=src)then
           do visited=1,reception(src,lev)%ngrid
              rank=reception(src,lev)%igrid(visited)
              key=oct_key(rank)
              if(any(key/=gridkey))cycle
              match=ICELL_OF(rank,c)
              local=myid
              exit
           enddo
        endif
        call MPI_ALLREDUCE(local,donor,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
        if(ierr/=MPI_SUCCESS)error stop 'donor choice'
        if(donor==ncpu+1)then
           if(myid==src)trial(idx,:)=row
        else
           if(donor==src)error stop 'self replay'
           if(myid==donor)then
              if(match<=0)error stop 'no sender cell'
              if(any(trial(match,:)/=0d0))error stop 'duplicate sender cell'
              trial(match,:)=row
              call record('SEND',src,donor,gridkey,c,row)
           endif
           if(myid==src)remote=remote+1
        endif
     enddo
  enddo
  do j=1,nvar
     call make_virtual_reverse_dp(trial(1,j),lev)
  enddo
  grid=headl(myid,lev)
  do k=1,numbl(myid,lev)
     do j=1,twotondim
        idx=ICELL_OF(grid,j)
        if(any(trial(idx,:)/=delta(idx,:)))error stop 'owner increment mismatch'
        if(any(delta(idx,:)/=0d0))then
           call record('OWNER',myid,0,oct_key(grid),j,trial(idx,:))
        endif
     enddo
     grid=next(grid)
  enddo
  write(*,'(A,7(1X,I0))') 'RAR_REPLAY_COUNT',myid,nstep_coarse,nstep,lev, &
       numbl(myid,lev)*twotondim,touched,remote
  deallocate(delta,trial)
contains
  function oct_key(g) result(pos)
    integer,intent(in)::g
    integer::pos(3)
    pos=modulo(nint(xg(g,1:3)*2**lev),2**lev)
    if(any(mod(pos,2)/=1))error stop 'invalid grid centre'
  end function
  subroutine record(kind,owner,sender,pos,child,values)
    character(*),intent(in)::kind
    integer,intent(in)::owner,sender,pos(3),child
    real(dp),intent(in)::values(nvar)
    write(*,'(A,9(1X,I0),*(1X,Z16.16))') 'RAR_REPLAY_'//kind,nstep_coarse,nstep,lev, &
         owner,sender,pos,child,transfer(values,[0_i8b])
  end subroutine
end subroutine
