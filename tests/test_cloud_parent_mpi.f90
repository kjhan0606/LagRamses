! Exchange child flags to a remote parent and return parent flags to its ghost.
program test_cloud_parent_mpi
  use amr_commons
  use mpi_mod
  use qumond_composite, only: composite_mesh_t
  use qumond_composite_clouds, only: distributed_cloud_map_t,mark_cloud_children,protect_cloud_parents
#include "amr_index.h"
  implicit none
  type(composite_mesh_t) :: mesh
  type(distributed_cloud_map_t) :: unused
  integer,allocatable :: hits(:)
  integer :: peer,lev,step,rank,ierr,added,expected,ghost
  logical :: started
  call MPI_Init(ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,ncpu,ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  if(ncpu/=2)error stop 'two ranks required'
  myid=rank+1;peer=3-myid
  ncoarse=1;amr_block_size=8;ngridmax=8;levelmin=2;nlevelmax=3;ordering='hilbert'
  allocate(numbtot(1,3),active(3),reception(2,3),emission(2,3))
  allocate(son(65),flag1(65),flag2(65))
  son=0;son(ICELL_OF(1,4))=4
  numbtot=2;emission%ngrid=0;reception%ngrid=0
  do lev=2,3
     allocate(active(lev)%igrid(1))
     active(lev)%ngrid=1;active(lev)%igrid=lev-1
     associate(e=>emission(peer,lev),r=>reception(peer,lev))
       allocate(e%igrid(1),r%igrid(1),e%f(8,1),r%f(8,1))
       e%ngrid=1;r%ngrid=1;e%igrid=lev-1;r%igrid=lev+1
     end associate
  enddo
  mesh%box=1d0;mesh%n=1;mesh%level=[3];mesh%cell=[ICELL_OF(2,8)]
  flag2=1
  do step=1,3
     flag1=0;started=.false.
     allocate(hits(merge(1,0,step==myid)));hits=1
     call mark_cloud_children(mesh,3,0.125d0,.false.,unused,hits,started)
     if(.not.started)error stop 'inactive guard'
     call protect_cloud_parents(2,.true.,added)
     expected=merge(1,0,peer==step);ghost=merge(1,0,myid==step)
     if(added/=expected.or.flag1(ICELL_OF(1,4))/=expected.or.flag1(ICELL_OF(3,4))/=ghost.or. &
          sum(flag1)/=expected+ghost)call MPI_Abort(MPI_COMM_WORLD,7,ierr)
     deallocate(hits)
  enddo
  call MPI_Barrier(MPI_COMM_WORLD,ierr)
  if(myid==1)print *, 'PASS remote cloud parent and ghost flags'
  call MPI_Finalize(ierr)
end program
