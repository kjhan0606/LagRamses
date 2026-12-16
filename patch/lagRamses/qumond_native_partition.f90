! Construct the composite stencil from the live RAMSES AMR hierarchy.
! Rebuild after a change in refinement or ownership. Cell numbers are local.
module qumond_native_partition
  use amr_commons, only: dp,ndim,nx,ny,nz,ngridmax,ncoarse,twotondim,boxlen,levelmin,nlevelmax, &
       simple_boundary,myid,ncpu,active,son,xg
  use, intrinsic :: iso_fortran_env, only: int64
  use morton_keys, only: morton_encode,MORTON_MAXBITS
  use morton_hash, only: mort_table,morton_hash_lookup
  use qumond_composite, only: composite_mesh_t,composite_exchange_t,composite_global_sum, &
       composite_exchange_init,composite_partition_geometry
#ifndef WITHOUTMPI
  use mpi_mod
#endif
#include "amr_index.h"
  implicit none
  private
  public :: build_qumond_native_partition
contains
  subroutine build_qumond_native_partition(mesh,exchange,ierr)
    type(composite_mesh_t),intent(out)::mesh
    type(composite_exchange_t),intent(out)::exchange
    integer,intent(out)::ierr
#ifndef WITHOUTMPI
    integer,allocatable::leaf_id(:),leaf_rank(:),ghost_slot(:),local_cells(:),local_levels(:)
    integer,allocatable::ghost_rank(:),ghost_id(:)
    integer::lev,g,grid,c,cell,i,slots,nface,pass,axis,sgn,status
    integer(int64)::faces,position(3),side
    logical::valid
    ierr=1
    exchange%comm=MPI_COMM_WORLD
    exchange%active=.true.
    valid=ndim==3.and.nx==1.and.ny==1.and.nz==1.and..not.simple_boundary.and.boxlen>0d0.and. &
         levelmin>=2.and.nlevelmax-1<=MORTON_MAXBITS.and.allocated(mort_table)
    if(failed(.not.valid))return
    mesh%box=boxlen
    do lev=levelmin,nlevelmax
       do g=1,active(lev)%ngrid
          grid=active(lev)%igrid(g)
          do c=1,twotondim
             cell=ICELL_OF(grid,c)
             if(son(cell)==0)mesh%n=mesh%n+1
          enddo
       enddo
    enddo
    allocate(leaf_id(size(son)),leaf_rank(size(son)),ghost_slot(size(son)))
    allocate(local_cells(mesh%n),local_levels(mesh%n))
    ! A received rank distinguishes a known refined cell from a missing oct.
    leaf_id=0;leaf_rank=0;ghost_slot=0;i=0
    do lev=levelmin,nlevelmax
       do g=1,active(lev)%ngrid
          grid=active(lev)%igrid(g)
          do c=1,twotondim
             cell=ICELL_OF(grid,c)
             leaf_rank(cell)=myid
             if(son(cell)/=0)cycle
             i=i+1;leaf_id(cell)=i
             local_cells(i)=cell;local_levels(i)=lev
          enddo
       enddo
       call make_virtual_fine_int_pair(leaf_id,leaf_rank,lev)
    enddo

    slots=mesh%n;valid=.true.
    do pass=1,2
       faces=0
       do i=1,mesh%n
          lev=local_levels(i);cell=local_cells(i)
          grid=IGRID_OF(cell);c=ICHILD_OF(cell)
          side=shiftl(1_int64,lev)
          position=nint(xg(grid,1:3)*real(side,dp),kind=int64)-1
          position=position+[ibits(c-1,0,1),ibits(c-1,1,1),ibits(c-1,2,1)]
          do axis=1,3
             do sgn=-1,1,2
                call visit_face()
             enddo
          enddo
       enddo
       if(failed(.not.valid.or.faces>huge(nface)))return
       if(pass==2)exit
       nface=int(faces)
       allocate(mesh%left(nface),mesh%right(nface),mesh%axis(nface),mesh%area(nface),mesh%distance(nface))
       allocate(mesh%center(3,slots),mesh%width(slots),mesh%level(slots),mesh%volume(mesh%n))
       allocate(ghost_rank(slots-mesh%n),ghost_id(slots-mesh%n))
       do i=1,mesh%n
          call set_geometry(i,local_cells(i),local_levels(i))
          mesh%volume(i)=mesh%width(i)**3
       enddo
    enddo
    mesh%nface=int(faces)
    if(failed(mesh%nface/=nface))return
    if(abs(composite_global_sum(exchange,sum(mesh%volume))/boxlen**3-1d0)>1d-12)return
    call composite_partition_geometry(mesh,status)
    if(failed(status/=0))return
    call composite_exchange_init(exchange,MPI_COMM_WORLD,mesh%n,ghost_rank,ghost_id,ierr)
    call move_alloc(local_cells,mesh%cell)
  contains
    logical function failed(local)
      logical,intent(in)::local
      failed=composite_global_sum(exchange,merge(1d0,0d0,local))>0d0
    end function

    integer function cell_at(coordinate,level) result(id)
      integer(int64),intent(in)::coordinate(3)
      integer,intent(in)::level
      integer::oct,child
      oct=morton_hash_lookup(mort_table(level), &
           morton_encode(coordinate(1)/2_int64,coordinate(2)/2_int64,coordinate(3)/2_int64))
      id=0
      if(oct<=0)return
      child=1+int(modulo(coordinate(1),2_int64)+2*modulo(coordinate(2),2_int64)+4*modulo(coordinate(3),2_int64))
      id=ICELL_OF(oct,child)
    end function

    subroutine visit_face()
      integer(int64)::neighbor(3),fine(3)
      integer::other,j,tangent(2),dim,subface
      neighbor=position
      neighbor(axis)=modulo(neighbor(axis)+sgn,side)
      other=cell_at(neighbor,lev)
      if(other==0)then
         if(lev==levelmin)then
            valid=.false.;return
         endif
         call add_subface(cell_at(neighbor/2_int64,lev-1),lev-1)
         return
      endif
      if(leaf_rank(other)==0)then
         valid=.false.;return
      endif
      if(leaf_id(other)>0)then
         call add_subface(other,lev)
         return
      endif
      if(lev==nlevelmax)then
         valid=.false.;return
      endif
      j=0
      do dim=1,3
         if(dim==axis)cycle
         j=j+1;tangent(j)=dim
      enddo
      do subface=0,3
         fine=2_int64*neighbor
         if(sgn<0)fine(axis)=fine(axis)+1
         fine(tangent(1))=fine(tangent(1))+ibits(subface,0,1)
         fine(tangent(2))=fine(tangent(2))+ibits(subface,1,1)
         call add_subface(cell_at(fine,lev+1),lev+1)
      enddo
    end subroutine

    subroutine add_subface(other,level)
      integer,intent(in)::other,level
      integer::j,f
      if(other<=0)then
         valid=.false.;return
      endif
      if(leaf_id(other)<=0.or.leaf_rank(other)<1.or.leaf_rank(other)>ncpu)then
         valid=.false.;return
      endif
      if(leaf_rank(other)==myid)then
         if(sgn<0)return
         j=leaf_id(other)
      else
         if(pass==1.and.ghost_slot(other)==0)then
            slots=slots+1;ghost_slot(other)=slots
         endif
         j=ghost_slot(other)
         if(pass==2)then
            call set_geometry(j,other,level)
            ghost_rank(j-mesh%n)=leaf_rank(other)-1
            ghost_id(j-mesh%n)=leaf_id(other)
         endif
      endif
      faces=faces+1
      if(pass==1)return
      f=int(faces)
      mesh%left(f)=merge(i,j,sgn>0);mesh%right(f)=merge(j,i,sgn>0);mesh%axis(f)=axis
      mesh%area(f)=min(mesh%width(i),mesh%width(j))**2
      mesh%distance(f)=0.5d0*(mesh%width(i)+mesh%width(j))
    end subroutine

    subroutine set_geometry(slot,id,level)
      integer,intent(in)::slot,id,level
      integer::oct,child,d
      real(dp)::width
      oct=IGRID_OF(id);child=ICHILD_OF(id)
      width=boxlen*0.5d0**level
      mesh%width(slot)=width;mesh%level(slot)=level
      do d=1,3
         mesh%center(d,slot)=xg(oct,d)*boxlen+(real(ibits(child-1,d-1,1),dp)-0.5d0)*width
      enddo
    end subroutine
#else
    ierr=1
#endif
  end subroutine
end module
