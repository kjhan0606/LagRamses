! Shared volume-integrated physical cloud assignment on the native octree.
module qumond_composite_clouds
  use amr_commons
  use qumond_composite, only: composite_mesh_t
  use dynamic_exchange, only: exchange_dp_records
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifndef WITHOUTMPI
  use mpi_mod, only: MPI_Abort,MPI_COMM_WORLD
#endif
#include "amr_index.h"
  implicit none
  private
  public :: mark_cloud_children,protect_cloud_parents
  public :: native_cloud_map, distributed_cloud_map_t
  public :: native_cloud_source_mpi, native_cloud_force_mpi

  type :: distributed_cloud_map_t
     private
     integer :: sources=0
     integer,allocatable :: ptr(:),leaf(:),owner(:),source(:)
     real(dp),allocatable :: weights(:)
  end type distributed_cloud_map_t
contains
  subroutine fail(reason)
    character(len=*),intent(in) :: reason
#ifndef WITHOUTMPI
    integer :: ignored
#endif
    write(*,*) 'Native composite cloud failed: ',myid,trim(reason)
    flush(6)
#ifndef WITHOUTMPI
    if(ncpu>1)call MPI_Abort(MPI_COMM_WORLD,3,ignored)
#endif
    call clean_stop
  end subroutine

  ! Reuse actual overlap indices from the last publication. A child on
  ! level L needs its parent if h_L <= cloud width < 2 h_L. Finer
  ! descendants already force this parent through the normal test_flag.
  subroutine mark_cloud_children(mesh,lev,width,distributed,map,local,started)
    type(composite_mesh_t),intent(in) :: mesh
    integer,intent(in) :: lev
    real(dp),intent(in) :: width
    logical,intent(in) :: distributed
    type(distributed_cloud_map_t),intent(in) :: map
    integer,allocatable,intent(in) :: local(:)
    logical,intent(inout) :: started
    real(dp) :: h
    integer :: g,j
    h=mesh%box*0.5d0**lev
    if(width<h.or.width>=2d0*h)return
    if(.not.started)then
       do g=1,active(lev)%ngrid
          do j=1,twotondim
             flag2(ICELL_OF(active(lev)%igrid(g),j))=0
          enddo
       enddo
       started=.true.
    endif
    if(distributed)then
       call mark(map%leaf)
    else
       call mark(local)
    endif
  contains
    subroutine mark(indices)
      integer,intent(in) :: indices(:)
      integer :: k,i
      do k=1,size(indices)
         i=indices(k)
         if(mesh%level(i)==lev)flag2(mesh%cell(i))=1
      enddo
    end subroutine
  end subroutine

  subroutine protect_cloud_parents(lev,distributed,added)
    integer,intent(in) :: lev
    logical,intent(in) :: distributed
    integer,intent(out) :: added
    integer :: g,j,parent,child,k
    ! The child oct may be owned elsewhere. Exchange before looking
    ! down from the active parent, then publish the union before smooth_fine.
    if(distributed)call make_virtual_fine_int(flag2(1),lev+1)
    added=0
    do g=1,active(lev)%ngrid
       do j=1,twotondim
          parent=ICELL_OF(active(lev)%igrid(g),j)
          child=son(parent)
          if(child<=0.or.flag1(parent)/=0)cycle
          do k=1,twotondim
             if(flag2(ICELL_OF(child,k))==0)cycle
             flag1(parent)=1
             added=added+1
             exit
          enddo
       enddo
    enddo
    if(distributed)call make_virtual_fine_int(flag1(1),lev)
  end subroutine

  subroutine native_cloud_map(mesh,positions,width,ptr,leaf,weights,max_error,owned_only)
    type(composite_mesh_t),intent(in) :: mesh
    real(dp),intent(in) :: positions(:,:),width
    integer,allocatable,intent(out) :: ptr(:),leaf(:)
    real(dp),allocatable,intent(out) :: weights(:)
    real(dp),intent(out) :: max_error
    logical,optional,intent(in) :: owned_only
    integer,allocatable :: lookup(:)
    integer :: cell,grid,parent
    logical :: partial
    integer :: p,k,sx,sy,sz,nweight
    real(dp) :: lo(3),hi(3),position(3),normalization
    partial=.false.
    if(present(owned_only))partial=owned_only
    if(size(positions,2)/=3.or..not.all(ieee_is_finite(positions)))call fail('invalid positions')
    if(.not.ieee_is_finite(width).or.width<=0d0.or.width>mesh%box)call fail('invalid physical width')
    if(size(positions,1)>huge(nweight)/8)call fail('cloud count exceeds integer range')
    if(size(positions,1)==0)then
       ! A rank with no received clouds still participates in the exchanges.
       ! Its empty local map needs no traversal of the AMR hierarchy.
       allocate(ptr(1),leaf(0),weights(0))
       ptr(1)=1;max_error=0d0
       return
    endif
    allocate(ptr(size(positions,1)+1),leaf(max(1,8*size(positions,1))))
    allocate(weights(size(leaf)),lookup(size(son)))
    lookup=0;nweight=0;max_error=0d0
    do k=1,mesh%n
       lookup(mesh%cell(k))=k
    enddo
    if(partial)then
       ! Keep only subtrees leading to an owned leaf. An active oct can
       ! have virtual ancestors, but every such parent must link to the oct.
       do k=1,mesh%n
          cell=mesh%cell(k)
          do while(cell>ncoarse)
             grid=IGRID_OF(cell)
             parent=father(grid)
             if(parent<=0.or.parent>size(son))call fail('owned oct has no parent')
             if(son(parent)/=grid)call fail('owned oct is disconnected from its parent')
             if(lookup(parent)<0)exit
             if(lookup(parent)>0)call fail('owned leaf is also a parent')
             lookup(parent)=-1
             cell=parent
          enddo
          if(cell<=ncoarse.and.cell/=1)call fail('periodic hierarchy has more than one root')
       enddo
    endif
    do p=1,size(positions,1)
       ptr(p)=nweight+1
       position=modulo(positions(p,:),mesh%box)
       do sz=-1,1
          do sy=-1,1
             do sx=-1,1
                lo=max(0d0,position+mesh%box*real([sx,sy,sz],dp)-0.5d0*width)
                hi=min(mesh%box,position+mesh%box*real([sx,sy,sz],dp)+0.5d0*width)
                if(any(hi<=lo))cycle
                if(partial.and.lookup(1)==0)cycle
                call visit(son(1),1,lo,hi)
             enddo
          enddo
       enddo
       if(partial)cycle
       if(nweight<ptr(p))call fail('cloud has no leaf recipients')
       normalization=sum(weights(ptr(p):nweight))
       max_error=max(max_error,abs(normalization-1d0))
       if(abs(normalization-1d0)>1d-12)call fail('cloud does not cover unit weight')
       weights(ptr(p):nweight)=weights(ptr(p):nweight)/normalization
    enddo
    ptr(size(positions,1)+1)=nweight+1
    leaf=leaf(:nweight);weights=weights(:nweight)
  contains
    recursive subroutine visit(grid,lev,low,high)
      integer,intent(in) :: grid,lev
      real(dp),intent(in) :: low(3),high(3)
      integer :: child,cell,d,index
      real(dp) :: center(3),dx,volume
      integer,allocatable :: new_leaf(:)
      real(dp),allocatable :: new_weights(:)
      if(grid<=0.or.lev>nlevelmax)call fail('invalid cloud traversal')
      dx=mesh%box*0.5d0**lev
      do child=1,twotondim
         do d=1,3
            center(d)=xg(grid,d)*mesh%box+(real(ibits(child-1,d-1,1),dp)-0.5d0)*dx
         enddo
         volume=product(max(0d0,min(high,center+0.5d0*dx)-max(low,center-0.5d0*dx)))
         if(volume==0d0)cycle
         cell=ICELL_OF(grid,child)
         if(partial.and.lookup(cell)==0)cycle
         if(son(cell)>0)then
            call visit(son(cell),lev+1,low,high)
         else
            index=lookup(cell)
            if(index<=0)call fail('cloud reached a leaf outside the native mesh')
            ! A fixed sub-base cloud must remain resolved everywhere it deposits.
            ! Check each publication, including periodic images after drift.
            if(width<mesh%width(index))call fail('cloud overlaps a leaf wider than its fixed width')
            if(nweight==size(leaf))then
               if(nweight>huge(nweight)/2)call fail('cloud overlap count exceeds integer range')
               allocate(new_leaf(2*size(leaf)),new_weights(2*size(weights)))
               new_leaf(1:nweight)=leaf;new_weights(1:nweight)=weights
               call move_alloc(new_leaf,leaf);call move_alloc(new_weights,weights)
            endif
            nweight=nweight+1;leaf(nweight)=index;weights(nweight)=volume/width**3
         endif
      enddo
    end subroutine
  end subroutine native_cloud_map
  ! Route a body to the owners of all parent-oct volume intersected by
  ! its periodic support. A rank can receive a body with no owned overlap.
  ! In particular, the rank of the centre is not enough on an AMR boundary.
  subroutine native_cloud_source_mpi(mesh,positions,width,masses,density,map)
    type(composite_mesh_t),intent(in) :: mesh
    real(dp),intent(in) :: positions(:,:),width,masses(:)
    real(dp),intent(inout) :: density(:)
    type(distributed_cloud_map_t),intent(out) :: map
    real(dp),allocatable :: records(:,:),received(:,:),loc(:,:),reply(:,:),check_weight(:)
    integer,allocatable :: destination(:),seen(:)
    real(dp) :: dx,position(3),center(3),lo(3),hi(3),point(nvector,ndim)
    real(qdp) :: key_lo(nvector),key_hi(nvector)
    integer :: p,k,i,n,ix,iy,iz,sx,sy,sz,first(3),last(3),ntile,domain,rank
    integer :: sent,nrecv,backend,bottom,top,mid,capacity
    real(dp),allocatable :: larger(:,:)
    integer,allocatable :: larger_destination(:)

    if(ordering/='hilbert'.or.use_cpubox_decomp.or..not.allocated(bound_key)) &
         call fail('distributed cloud source requires Hilbert decomposition')
    if(ndim/=3.or.ncoarse/=1.or.levelmin<2.or.mesh%box/=boxlen)call fail('invalid distributed cloud domain')
    if(size(density)/=mesh%n.or.size(positions,2)/=3.or.size(masses)/=size(positions,1)) &
         call fail('invalid distributed cloud source shape')
    if(.not.all(ieee_is_finite(positions)).or..not.all(ieee_is_finite(masses)).or.any(masses<0d0)) &
         call fail('invalid distributed cloud bodies')
    if(.not.ieee_is_finite(width).or.width<=0d0.or.width>mesh%box)call fail('invalid distributed cloud width')

    ntile=2**(levelmin-1)
    dx=mesh%box/real(ntile,dp)
    n=size(masses)
    allocate(seen(ncpu),records(6,max(1,n)),destination(max(1,n)))
    seen=0;sent=0
    do p=1,n
       position=modulo(positions(p,:),mesh%box)
       do sz=-1,1
          do sy=-1,1
             do sx=-1,1
                center=position+mesh%box*real([sx,sy,sz],dp)
                lo=max(0d0,center-0.5d0*width);hi=min(mesh%box,center+0.5d0*width)
                if(any(hi<=lo))cycle
                first=max(0,floor(lo/dx));last=min(ntile-1,ceiling(hi/dx)-1)
                do iz=first(3),last(3)
                   do iy=first(2),last(2)
                      do ix=first(1),last(1)
                         point(1,:)=(real([ix,iy,iz],dp)+0.5d0)*dx
                         call cmp_minmaxorder(point,key_lo,key_hi,dx,1)
                         bottom=1;top=ndomain
                         do while(bottom<top)
                            mid=bottom+(top-bottom)/2
                            if(key_lo(1)<bound_key(mid))then
                               top=mid
                            else
                               bottom=mid+1
                            endif
                         enddo
                         do domain=bottom,ndomain
                            if(bound_key(domain-1)>=key_hi(1))exit
                            rank=mod(domain-1,ncpu)+1
                            if(seen(rank)==p)cycle
                            seen(rank)=p
                            if(sent==size(destination))then
                               if(sent>huge(sent)/2)call fail('cloud route count exceeds integer range')
                               capacity=2*sent
                               allocate(larger(6,capacity),larger_destination(capacity))
                               larger(:,:sent)=records;larger_destination(:sent)=destination
                               call move_alloc(larger,records)
                               call move_alloc(larger_destination,destination)
                            endif
                            sent=sent+1;destination(sent)=rank
                            records(:,sent)=[position,masses(p),real(p,dp),real(myid,dp)]
                         enddo
                      enddo
                   enddo
                enddo
             enddo
          enddo
       enddo
    enddo
    call exchange_dp_records(records,sent,destination,6,received,nrecv,backend)
    deallocate(records,destination)
    allocate(loc(nrecv,3))
    loc=transpose(received(1:3,:nrecv))
    map%owner=nint(received(6,:nrecv));map%source=nint(received(5,:nrecv))
    map%sources=n
    block
      real(dp) :: unused_error
      call native_cloud_map(mesh,loc,width,map%ptr,map%leaf,map%weights,unused_error,owned_only=.true.)
    end block

    allocate(reply(2,nrecv),check_weight(n))
    do p=1,nrecv
       reply(:,p)=[real(map%source(p),dp),sum(map%weights(map%ptr(p):map%ptr(p+1)-1))]
    enddo
    call exchange_dp_records(reply,nrecv,map%owner,2,records,sent,backend)
    check_weight=0d0
    do p=1,sent
       i=nint(records(1,p))
       if(i<1.or.i>n)call fail('invalid distributed cloud source index')
       check_weight(i)=check_weight(i)+records(2,p)
    enddo
    if(any(abs(check_weight-1d0)>1d-12))call fail('distributed cloud does not cover unit weight')

    do p=1,nrecv
       do k=map%ptr(p),map%ptr(p+1)-1
          i=map%leaf(k)
          density(i)=density(i)+received(4,p)*map%weights(k)/mesh%volume(i)
       enddo
    enddo
  end subroutine native_cloud_source_mpi

  ! The same overlaps used for mass assignment give the adjoint force
  ! interpolation. Receipts refer to local source indices for this epoch.
  subroutine native_cloud_force_mpi(mesh,map,force,accel)
    type(composite_mesh_t),intent(in) :: mesh
    type(distributed_cloud_map_t),intent(in) :: map
    real(dp),intent(in) :: force(:,:)
    real(dp),intent(out) :: accel(:,:)
    real(dp),allocatable :: reply(:,:),received(:,:)
    integer :: p,k,i,nrecv,backend

    if(size(force,2)/=3.or.size(accel,1)/=map%sources.or.size(accel,2)/=3) &
         call fail('invalid distributed cloud force shape')
    allocate(reply(4,size(map%source)))
    reply=0d0
    do p=1,size(map%source)
       reply(1,p)=real(map%source(p),dp)
       do k=map%ptr(p),map%ptr(p+1)-1
          i=mesh%cell(map%leaf(k))
          reply(2:4,p)=reply(2:4,p)+map%weights(k)*force(i,:)
       enddo
    enddo
    call exchange_dp_records(reply,size(map%source),map%owner,4,received,nrecv,backend)
    accel=0d0
    do p=1,nrecv
       i=nint(received(1,p))
       if(i<1.or.i>map%sources)call fail('invalid distributed cloud force index')
       accel(i,:)=accel(i,:)+received(2:4,p)
    enddo
    if(.not.all(ieee_is_finite(accel)))call fail('nonfinite distributed cloud acceleration')
  end subroutine native_cloud_force_mpi
end module qumond_composite_clouds
