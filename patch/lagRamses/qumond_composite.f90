! Native periodic leaf/subface geometry and conservative scalar operators.
! composite_solve reports its residual; hierarchy force publication is separate.
module qumond_composite
  use amr_commons
#if defined(USE_FFTW) && (NPRE == 8)
#define QH_BASE_FFT
  use, intrinsic :: iso_c_binding
#endif
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
#ifndef WITHOUTMPI
  use mpi_mod
#endif
#include "amr_index.h"
  implicit none
  private
#ifdef QH_BASE_FFT
#ifndef WITHOUTMPI
  include 'fftw3-mpi.f03'
#else
  include 'fftw3.f03'
#endif
#endif
  ! A local workspace belongs to one fixed mesh evaluation, never the AMR hierarchy.
#if defined(QH_BASE_FFT) && !defined(WITHOUTMPI)
  ! One bidirectional route between an AMR partition and FFTW's slab owners.
  ! Each requested base cell occurs once per requesting rank. A refined
  ! parent may have contributions from several ranks.
  type fft_route_t
     integer,allocatable :: to_count(:),to_start(:),from_count(:),from_start(:)
     integer,allocatable :: grid_index(:),slab_index(:)
     real(dp),allocatable :: local(:),remote(:)
  end type
#endif
  type base_inverse_t
     logical :: enabled=.false.
     real(dp),allocatable :: diagonal(:)
#ifdef QH_BASE_FFT
     type(c_ptr) :: forward=c_null_ptr,backward=c_null_ptr
     integer,allocatable :: parent(:,:),neighbor(:,:)
     real(dp),allocatable :: fraction(:,:)
     real(dp),allocatable :: cube(:,:,:),green(:,:,:),lap(:)
     complex(c_double_complex),allocatable :: spectrum(:,:,:)
#ifndef WITHOUTMPI
     logical :: distributed=.false.
     logical :: sparse=.false.
     type(fft_route_t) :: route
     integer :: slab_planes=0
     integer,allocatable :: slab_counts(:),slab_offsets(:)
     real(dp),allocatable :: slab(:),packed(:)
#endif
#endif
   contains
     final :: destroy_base_inverse
  end type
  public :: composite_mesh_t, composite_native_build, composite_apply, composite_phantom
  public :: composite_slopes, composite_face_gradient, composite_solve, composite_solve_qumond
  type composite_mesh_t
     integer :: n=0,nface=0
     real(dp) :: box=0d0
     integer,allocatable :: cell(:),level(:),left(:),right(:),axis(:)
     integer,allocatable :: correction_slot(:),correction_leaf(:),correction_face(:)
     real(dp),allocatable :: center(:,:),width(:),volume(:),area(:),distance(:),inverse(:,:,:)
  end type
  ! Rank-local leaf identifiers on the sending rank are used only at setup.
  ! A stencil owns the first mesh%n slots and keeps remote endpoints after them.
  ! Shared faces use the same positively oriented descriptor on both ranks.
  type,public :: composite_exchange_t
     integer :: comm=-1
     logical :: active=.false.
     integer,allocatable :: send_count(:),recv_count(:),send_start(:),recv_start(:)
     integer,allocatable :: send_index(:),recv_index(:)
  end type
  public :: composite_exchange_init, composite_partition_geometry, composite_global_sum
  public :: composite_global_extreme
contains

  subroutine composite_exchange_init(exchange,comm,nowned,owner,owner_index,ierr)
    type(composite_exchange_t),intent(out)::exchange
    integer,intent(in)::comm,nowned,owner(:),owner_index(:)
    integer,intent(out)::ierr
#ifndef WITHOUTMPI
    integer::nrank,rank,stat,j,k,ig,requested
    integer,allocatable::cursor(:),request(:)
    ierr=1
    call MPI_Comm_size(comm,nrank,stat)
    if(stat/=MPI_SUCCESS)return
    call MPI_Comm_rank(comm,rank,stat)
    if(stat/=MPI_SUCCESS)return
    exchange%comm=comm
    exchange%active=.true.
    if(.not.collective_valid(exchange,nowned>=0.and.size(owner)==size(owner_index).and. &
         all(owner>=0.and.owner<nrank.and.owner/=rank).and.all(owner_index>0)))return
    allocate(exchange%recv_count(0:nrank-1),exchange%send_count(0:nrank-1), &
         exchange%recv_start(0:nrank-1),exchange%send_start(0:nrank-1),cursor(0:nrank-1))
    exchange%recv_count=0
    do ig=1,size(owner)
       j=owner(ig)
       exchange%recv_count(j)=exchange%recv_count(j)+1
    enddo
    call MPI_Alltoall(exchange%recv_count,1,MPI_INTEGER,exchange%send_count,1,MPI_INTEGER,comm,stat)
    if(stat/=MPI_SUCCESS)return
    if(.not.collective_valid(exchange,sum(int(exchange%send_count,int64))<=huge(1)/3_int64.and. &
         size(owner)<=huge(1)/3))return
    exchange%recv_start(0)=0;exchange%send_start(0)=0
    do j=1,nrank-1
       exchange%recv_start(j)=exchange%recv_start(j-1)+exchange%recv_count(j-1)
       exchange%send_start(j)=exchange%send_start(j-1)+exchange%send_count(j-1)
    enddo
    cursor=exchange%recv_start
    allocate(request(max(1,size(owner))),exchange%recv_index(size(owner)))
    do ig=1,size(owner)
       j=owner(ig);k=cursor(j)+1;cursor(j)=k
       request(k)=owner_index(ig)
       exchange%recv_index(k)=nowned+ig
    enddo
    requested=sum(exchange%send_count)
    allocate(exchange%send_index(max(1,requested)))
    call MPI_Alltoallv(request,exchange%recv_count,exchange%recv_start,MPI_INTEGER, &
         exchange%send_index,exchange%send_count,exchange%send_start,MPI_INTEGER,comm,stat)
    if(stat/=MPI_SUCCESS)return
    if(.not.collective_valid(exchange,all(exchange%send_index(:requested)>0.and. &
         exchange%send_index(:requested)<=nowned)))return
    ierr=0
#else
    ierr=1
#endif
  end subroutine

  logical function collective_valid(exchange,local) result(valid)
    type(composite_exchange_t),optional,intent(in)::exchange
    logical,intent(in)::local
#ifndef WITHOUTMPI
    integer::stat
#endif
    valid=local
#ifndef WITHOUTMPI
    if(.not.present(exchange))return
    if(.not.exchange%active)return
    call MPI_Allreduce(local,valid,1,MPI_LOGICAL,MPI_LAND,exchange%comm,stat)
    if(stat/=MPI_SUCCESS)valid=.false.
#endif
  end function

  real(dp) function composite_global_extreme(exchange,local,minimum) result(value)
    type(composite_exchange_t),optional,intent(in)::exchange
    real(dp),intent(in)::local
    logical,intent(in)::minimum
#ifndef WITHOUTMPI
    integer::status
#endif
    value=local
#ifndef WITHOUTMPI
    if(.not.present(exchange))return
    if(.not.exchange%active)return
    call MPI_Allreduce(local,value,1,MPI_DOUBLE_PRECISION,merge(MPI_MIN,MPI_MAX,minimum),exchange%comm,status)
    if(status/=MPI_SUCCESS)value=ieee_value(local,ieee_quiet_nan)
#endif
  end function

  real(dp) function composite_global_sum(exchange,local) result(total)
    type(composite_exchange_t),optional,intent(in)::exchange
    real(dp),intent(in)::local
#ifndef WITHOUTMPI
    integer::stat
#endif
    total=local
#ifndef WITHOUTMPI
    if(.not.present(exchange))return
    if(.not.exchange%active)return
    call MPI_Allreduce(local,total,1,MPI_DOUBLE_PRECISION,MPI_SUM,exchange%comm,stat)
    if(stat/=MPI_SUCCESS)total=ieee_value(total,ieee_quiet_nan)
#endif
  end function

  subroutine exchange_field(exchange,field,ierr,slot_map)
    type(composite_exchange_t),intent(in)::exchange
    real(dp),intent(inout)::field(:,:)
    integer,intent(out)::ierr
    integer,optional,intent(in)::slot_map(:)
#ifndef WITHOUTMPI
    real(dp),allocatable::send(:,:),receive(:,:)
    integer::ncomponent,ns,nr,slot,stat,index
    if(.not.exchange%active)then
       ierr=0;return
    endif
    ncomponent=size(field,1)
    ns=sum(exchange%send_count);nr=size(exchange%recv_index)
    allocate(send(ncomponent,max(1,ns)),receive(ncomponent,max(1,nr)))
    if(present(slot_map))then
       send=0d0
       do slot=1,ns
          index=slot_map(exchange%send_index(slot))
          if(index>0)send(:,slot)=field(:,index)
       enddo
    else
       do slot=1,ns
          send(:,slot)=field(:,exchange%send_index(slot))
       enddo
    endif
    call MPI_Alltoallv(send,ncomponent*exchange%send_count,ncomponent*exchange%send_start,MPI_DOUBLE_PRECISION, &
         receive,ncomponent*exchange%recv_count,ncomponent*exchange%recv_start,MPI_DOUBLE_PRECISION, &
         exchange%comm,stat)
    if(stat/=MPI_SUCCESS)then
       ierr=1;return
    endif
    if(present(slot_map))then
       do slot=1,nr
          index=slot_map(exchange%recv_index(slot))
          if(index>0)field(:,index)=receive(:,slot)
       enddo
    else
       do slot=1,nr
          field(:,exchange%recv_index(slot))=receive(:,slot)
       enddo
    endif
    ierr=0
#else
    ierr=1
#endif
  end subroutine
  integer function locate_leaf(point) result(cell)
    real(dp),intent(in)::point(3)
    real(dp)::q(3)
    integer::grid,lev,child,d
    q=modulo(point,boxlen)/boxlen
    grid=son(1);cell=0
    if(grid<=0)return
    do lev=1,nlevelmax
       child=1
       do d=1,3
          if(q(d)>=xg(grid,d))child=child+2**(d-1)
       enddo
       cell=ICELL_OF(grid,child)
       if(son(cell)==0)return
       grid=son(cell)
    enddo
    cell=0
  end function

  subroutine composite_native_build(mesh,ierr)
    type(composite_mesh_t),intent(out)::mesh
    integer,intent(out)::ierr
    integer,allocatable::lookup(:),forward(:,:)
    integer(int64)::face_count
    integer::lev,g,grid,c,cell,i,j,a,b,d,sgn1,sgn2,tangent(2),k,f,l,r
    real(dp)::point(3),w
    ierr=1
    if(ndim/=3.or.ncpu/=1.or.nx/=1.or.ny/=1.or.nz/=1.or.simple_boundary.or. &
         nlevelmax<=levelmin.or.levelmin<2.or.boxlen<=0d0)return
    mesh%box=boxlen
    mesh%n=0
    do lev=levelmin,nlevelmax
       do g=1,active(lev)%ngrid
          do c=1,twotondim
             cell=ICELL_OF(active(lev)%igrid(g),c)
             if(son(cell)==0)mesh%n=mesh%n+1
          enddo
       enddo
    enddo
    if(mesh%n==0)return
    allocate(mesh%cell(mesh%n),mesh%level(mesh%n),mesh%center(3,mesh%n))
    allocate(mesh%width(mesh%n),mesh%volume(mesh%n),lookup(size(son)))
    lookup=0;i=0
    do lev=levelmin,nlevelmax
       w=boxlen*0.5d0**lev
       do g=1,active(lev)%ngrid
          grid=active(lev)%igrid(g)
          do c=1,twotondim
             cell=ICELL_OF(grid,c)
             if(son(cell)/=0)cycle
             i=i+1;mesh%cell(i)=cell;mesh%level(i)=lev;lookup(cell)=i
             mesh%width(i)=w;mesh%volume(i)=w**3
             do d=1,3
                mesh%center(d,i)=xg(grid,d)*boxlen+ &
                     (real(ibits(c-1,d-1,1),dp)-0.5d0)*w
             enddo
          enddo
       enddo
    enddo
    if(abs(sum(mesh%volume)-boxlen**3)>1d-12*boxlen**3)return
    ! Each positive face contributes one edge, or four subfaces when the
    ! neighbor is finer. Keep the first probe to avoid repeating the tree walk.
    face_count=3_int64*mesh%n
    allocate(forward(3,mesh%n))
    do i=1,mesh%n
       do a=1,3
          ! Probe one eighth of a cell beyond the face, inside the adjacent
          ! octant even for a fine neighbour. A tiny offset rounds away at depth.
          point=mesh%center(:,i);point(a)=point(a)+mesh%width(i)*0.625d0
          cell=locate_leaf(point)
          if(cell<=0)return
          j=lookup(cell)
          if(j<=0)return
          if(abs(mesh%level(j)-mesh%level(i))>1)then
             ierr=2;return
          endif
          forward(a,i)=j
          if(mesh%level(j)>mesh%level(i))face_count=face_count+3_int64
       enddo
    enddo
    if(face_count>huge(mesh%nface))return
    allocate(mesh%left(face_count),mesh%right(face_count),mesh%axis(face_count))
    allocate(mesh%area(face_count),mesh%distance(face_count))
    do i=1,mesh%n
       do a=1,3
          j=forward(a,i)
          if(mesh%width(j)<mesh%width(i))then
             k=0
             do d=1,3
                if(d==a)cycle
                k=k+1;tangent(k)=d
             enddo
             do sgn1=-1,1,2
                do sgn2=-1,1,2
                   point=mesh%center(:,i);point(a)=point(a)+mesh%width(i)*0.625d0
                   point(tangent(1))=point(tangent(1))+sgn1*mesh%width(i)*0.25d0
                   point(tangent(2))=point(tangent(2))+sgn2*mesh%width(i)*0.25d0
                   cell=locate_leaf(point)
                   if(cell<=0)return
                   j=lookup(cell)
                   if(j<=0)return
                   if(mesh%level(j)/=mesh%level(i)+1)then
                      ierr=2;return
                   endif
                   call append_face(i,j,a)
                enddo
             enddo
          else
             call append_face(i,j,a)
          endif
       enddo
    enddo
    if(mesh%nface/=face_count)return
    deallocate(lookup,forward)
    call composite_partition_geometry(mesh,ierr)
  contains
    subroutine append_face(l,r,a)
      integer,intent(in)::l,r,a
      mesh%nface=mesh%nface+1
      f=mesh%nface
      mesh%left(f)=l;mesh%right(f)=r;mesh%axis(f)=a
      mesh%area(f)=min(mesh%width(l),mesh%width(r))**2
      mesh%distance(f)=0.5d0*(mesh%width(l)+mesh%width(r))
    end subroutine
  end subroutine

  subroutine composite_partition_geometry(mesh,ierr)
    type(composite_mesh_t),intent(inout)::mesh
    integer,intent(out)::ierr
    real(dp),allocatable::coverage(:,:,:)
    integer::f,l,r,a,b,i,slots
    real(dp)::delta(3),w,det,mat(3,3),scale
    ierr=1
    slots=size(mesh%width)
    if(mesh%n<0.or.mesh%n>slots.or.size(mesh%center,2)/=slots.or.size(mesh%volume)/=mesh%n)return
    if(any(mesh%left<1.or.mesh%left>slots).or.any(mesh%right<1.or.mesh%right>slots))return
    if(any(mesh%left>mesh%n.and.mesh%right>mesh%n).or.any(mesh%axis<1.or.mesh%axis>3))return
    if(any(mesh%distance<=0d0).or.any(mesh%area<=0d0).or.mesh%box<=0d0)return
    if(allocated(mesh%inverse))deallocate(mesh%inverse)
    allocate(coverage(3,2,mesh%n),mesh%inverse(3,3,mesh%n))
    ! Accumulate the local least-squares matrices in their final storage.
    ! Each cell's matrix is replaced by its inverse after the face pass.
    coverage=0d0;mesh%inverse=0d0
    do f=1,mesh%nface
       l=mesh%left(f);r=mesh%right(f);a=mesh%axis(f)
       if(l<=mesh%n)coverage(a,1,l)=coverage(a,1,l)+mesh%area(f)
       if(r<=mesh%n)coverage(a,2,r)=coverage(a,2,r)+mesh%area(f)
       delta=mesh%center(:,r)-mesh%center(:,l)
       delta=delta-mesh%box*anint(delta/mesh%box)
       w=mesh%area(f)/mesh%distance(f)
       do a=1,3
          do b=1,3
             if(l<=mesh%n)mesh%inverse(a,b,l)=mesh%inverse(a,b,l)+w*delta(a)*delta(b)
             if(r<=mesh%n)mesh%inverse(a,b,r)=mesh%inverse(a,b,r)+w*delta(a)*delta(b)
          enddo
       enddo
    enddo
    do i=1,mesh%n
       if(any(abs(coverage(:,:,i)-mesh%width(i)**2)>1d-12*mesh%width(i)**2))return
       mat=mesh%inverse(:,:,i);scale=maxval(abs(mat))
       det=mat(1,1)*(mat(2,2)*mat(3,3)-mat(2,3)*mat(3,2)) &
          -mat(1,2)*(mat(2,1)*mat(3,3)-mat(2,3)*mat(3,1)) &
          +mat(1,3)*(mat(2,1)*mat(3,2)-mat(2,2)*mat(3,1))
       if(det<=1d-12*scale**3)return
       mesh%inverse(1,1,i)=(mat(2,2)*mat(3,3)-mat(2,3)*mat(3,2))/det
       mesh%inverse(1,2,i)=(mat(1,3)*mat(3,2)-mat(1,2)*mat(3,3))/det
       mesh%inverse(1,3,i)=(mat(1,2)*mat(2,3)-mat(1,3)*mat(2,2))/det
       mesh%inverse(2,1,i)=(mat(2,3)*mat(3,1)-mat(2,1)*mat(3,3))/det
       mesh%inverse(2,2,i)=(mat(1,1)*mat(3,3)-mat(1,3)*mat(3,1))/det
       mesh%inverse(2,3,i)=(mat(1,3)*mat(2,1)-mat(1,1)*mat(2,3))/det
       mesh%inverse(3,1,i)=(mat(2,1)*mat(3,2)-mat(2,2)*mat(3,1))/det
       mesh%inverse(3,2,i)=(mat(1,2)*mat(3,1)-mat(1,1)*mat(3,2))/det
       mesh%inverse(3,3,i)=(mat(1,1)*mat(2,2)-mat(1,2)*mat(2,1))/det
    enddo
    call prepare_correction_stencil(mesh)
    ierr=0
  end subroutine

  subroutine prepare_correction_stencil(mesh)
    type(composite_mesh_t),intent(inout)::mesh
    integer::f,l,r,i,nface,nleaf,pass
    if(allocated(mesh%correction_slot))deallocate(mesh%correction_slot,mesh%correction_leaf,mesh%correction_face)
    allocate(mesh%correction_slot(size(mesh%width)))
    mesh%correction_slot=0
    ! Only the coarse endpoint of an unequal face needs a transverse slope.
    do f=1,mesh%nface
       l=mesh%left(f);r=mesh%right(f)
       if(mesh%width(l)>mesh%width(r))mesh%correction_slot(l)=1
       if(mesh%width(r)>mesh%width(l))mesh%correction_slot(r)=1
    enddo
    allocate(mesh%correction_leaf(sum(mesh%correction_slot)))
    nleaf=0
    do i=1,size(mesh%width)
       if(mesh%correction_slot(i)==0)cycle
       nleaf=nleaf+1
       mesh%correction_slot(i)=nleaf
       mesh%correction_leaf(nleaf)=i
    enddo
    ! Every face incident to a selected owned leaf enters its least-squares
    ! slope, including equal-width faces. Preserve the original face order.
    do pass=1,2
       nface=0
       do f=1,mesh%nface
          l=mesh%left(f);r=mesh%right(f)
          if((l>mesh%n.or.mesh%correction_slot(l)==0).and.(r>mesh%n.or.mesh%correction_slot(r)==0))cycle
          nface=nface+1
          if(pass==2)mesh%correction_face(nface)=f
       enddo
       if(pass==1)allocate(mesh%correction_face(nface))
    enddo
  end subroutine

  subroutine correction_slopes(mesh,p,gradient,ierr)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::p(:)
    real(dp),intent(out)::gradient(:,:)
    integer,intent(out)::ierr
    integer::f,l,r,i,j,ls,rs
    real(dp)::delta(3),term(3)
    ierr=1;gradient=0d0
    if(.not.all(ieee_is_finite(p)))return
    do j=1,size(mesh%correction_face)
       f=mesh%correction_face(j);l=mesh%left(f);r=mesh%right(f)
       ls=mesh%correction_slot(l);rs=mesh%correction_slot(r)
       delta=mesh%center(:,r)-mesh%center(:,l)
       delta=delta-mesh%box*anint(delta/mesh%box)
       term=mesh%area(f)/mesh%distance(f)*delta*(p(r)-p(l))
       if(l<=mesh%n.and.ls>0)gradient(:,ls)=gradient(:,ls)+term
       if(r<=mesh%n.and.rs>0)gradient(:,rs)=gradient(:,rs)+term
    enddo
    do j=1,size(mesh%correction_leaf)
       i=mesh%correction_leaf(j)
       if(i>mesh%n)exit
       gradient(:,j)=matmul(mesh%inverse(:,:,i),gradient(:,j))
    enddo
    if(.not.all(ieee_is_finite(gradient)))return
    ierr=0
  end subroutine

  subroutine slopes_field(mesh,p,gradient,ierr)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::p(:)
    real(dp),intent(out)::gradient(:,:)
    integer,intent(out)::ierr
    integer::f,l,r,i
    real(dp)::delta(3),term(3)
    ierr=1;gradient=0d0
    if(size(p)/=size(mesh%width).or.size(gradient,1)/=3.or.size(gradient,2)/=mesh%n)return
    if(.not.all(ieee_is_finite(p)))return
    do f=1,mesh%nface
       l=mesh%left(f);r=mesh%right(f)
       delta=mesh%center(:,r)-mesh%center(:,l)
       delta=delta-mesh%box*anint(delta/mesh%box)
       term=mesh%area(f)/mesh%distance(f)*delta*(p(r)-p(l))
       if(l<=mesh%n)gradient(:,l)=gradient(:,l)+term
       if(r<=mesh%n)gradient(:,r)=gradient(:,r)+term
    enddo
    do i=1,mesh%n
       gradient(:,i)=matmul(mesh%inverse(:,:,i),gradient(:,i))
    enddo
    if(.not.all(ieee_is_finite(gradient)))return
    ierr=0
  end subroutine

  subroutine composite_face_gradient(mesh,p,gradient,f,vector)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::p(:),gradient(:,:)
    integer,intent(in)::f
    real(dp),intent(out)::vector(3)
    integer::l,r,a
    real(dp)::pl,pr,delta(3)
    l=mesh%left(f);r=mesh%right(f);a=mesh%axis(f)
    pl=p(l);pr=p(r)
    delta=mesh%center(:,r)-mesh%center(:,l)
    delta=delta-mesh%box*anint(delta/mesh%box);delta(a)=0d0
    if(mesh%width(l)>mesh%width(r))pl=pl+dot_product(gradient(:,l),delta)
    if(mesh%width(r)>mesh%width(l))pr=pr-dot_product(gradient(:,r),delta)
    vector=0.5d0*(gradient(:,l)+gradient(:,r))
    vector(a)=(pr-pl)/mesh%distance(f)
  end subroutine

  subroutine composite_slopes(mesh,p,gradient,ierr,exchange)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::p(:)
    real(dp),intent(out)::gradient(:,:)
    integer,intent(out)::ierr
    type(composite_exchange_t),optional,intent(in)::exchange
    real(dp),allocatable::potential(:,:),slope(:,:)
    if(present(exchange))then
       ierr=1
       if(.not.collective_valid(exchange,size(gradient,1)==3.and.size(gradient,2)==mesh%n))return
       call face_fields(mesh,p,potential,slope,ierr,exchange)
       if(ierr/=0)return
       gradient=slope(:,:mesh%n)
    else
       call slopes_field(mesh,p,gradient,ierr)
    endif
  end subroutine

  subroutine face_fields(mesh,p,potential,slope,ierr,exchange,correction_only)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::p(:)
    real(dp),allocatable,intent(out)::potential(:,:),slope(:,:)
    integer,intent(out)::ierr
    type(composite_exchange_t),intent(in)::exchange
    logical,optional,intent(in)::correction_only
    logical::compact
    integer::slots
    slots=size(mesh%width)
    ierr=1
    if(.not.collective_valid(exchange,exchange%active.and.size(p)==mesh%n.and. &
         all(ieee_is_finite(p)).and.allocated(exchange%recv_index)))return
    if(.not.collective_valid(exchange,slots==mesh%n+size(exchange%recv_index)))return
    compact=.false.
    if(present(correction_only))compact=correction_only
    allocate(potential(1,slots))
    if(compact)then
       allocate(slope(3,size(mesh%correction_leaf)))
    else
       allocate(slope(3,slots))
    endif
    potential(1,:mesh%n)=p
    call exchange_field(exchange,potential,ierr)
    if(.not.collective_valid(exchange,ierr==0))then
       ierr=1;return
    endif
    if(compact)then
       call correction_slopes(mesh,potential(1,:),slope,ierr)
    else
       call slopes_field(mesh,potential(1,:),slope(:,:mesh%n),ierr)
    endif
    if(.not.collective_valid(exchange,ierr==0))then
       ierr=1;return
    endif
    if(compact)then
       call exchange_field(exchange,slope,ierr,mesh%correction_slot)
    else
       call exchange_field(exchange,slope,ierr)
    endif
  end subroutine

  subroutine linear_divergence(mesh,p,gradient,result,ierr)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::p(:),gradient(:,:)
    real(dp),intent(out)::result(:)
    integer,intent(out)::ierr
    integer::f,l,r
    real(dp)::pl,pr,delta(3),term
    result=0d0
    do f=1,mesh%nface
       l=mesh%left(f);r=mesh%right(f)
       pl=p(l);pr=p(r)
       if(mesh%width(l)/=mesh%width(r))then
          delta=mesh%center(:,r)-mesh%center(:,l)
          delta=delta-mesh%box*anint(delta/mesh%box)
          delta(mesh%axis(f))=0d0
          if(mesh%width(l)>mesh%width(r))then
             pl=pl+dot_product(gradient(:,mesh%correction_slot(l)),delta)
          else
             pr=pr-dot_product(gradient(:,mesh%correction_slot(r)),delta)
          endif
       endif
       term=mesh%area(f)*((pr-pl)/mesh%distance(f))
       if(l<=mesh%n)result(l)=result(l)+term
       if(r<=mesh%n)result(r)=result(r)-term
    enddo
    result=result/mesh%volume
    ierr=0
    if(.not.all(ieee_is_finite(result)))ierr=2
  end subroutine

  subroutine composite_apply(mesh,p,laplacian,ierr,exchange)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::p(:)
    real(dp),intent(out)::laplacian(:)
    integer,intent(out)::ierr
    type(composite_exchange_t),optional,intent(in)::exchange
    real(dp),allocatable::gradient(:,:),potential(:,:)
    ierr=1
    if(.not.collective_valid(exchange,size(laplacian)==mesh%n.and.size(p)==mesh%n))return
    if(present(exchange))then
       call face_fields(mesh,p,potential,gradient,ierr,exchange,correction_only=.true.)
       if(.not.collective_valid(exchange,ierr==0))then
          ierr=1;return
       endif
       call linear_divergence(mesh,potential(1,:),gradient,laplacian,ierr)
       if(.not.collective_valid(exchange,ierr==0))ierr=2
    else
       allocate(gradient(3,size(mesh%correction_leaf)))
       call correction_slopes(mesh,p,gradient,ierr)
       if(ierr/=0)return
       call linear_divergence(mesh,p,gradient,laplacian,ierr)
    endif
  end subroutine

  subroutine phantom_divergence(mesh,p,gradient,rho,a0,fourpi,external,ierr)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::p(:),gradient(:,:),a0,fourpi,external(3)
    real(dp),intent(out)::rho(:)
    integer,intent(out)::ierr
    integer::f,l,r
    real(dp)::vector(3),term,mag,boost,external_flux(3),normal_flux
    logical::recenter
    ! A constant flux has zero finite-volume divergence on a closed cell.
    ! Remove it before accumulating the much smaller perturbation fluxes.
    external_flux=0d0
    mag=sqrt(sum(external**2))
    recenter=mag>0d0
    if(recenter)then
       boost=2d0*(a0/mag)/(sqrt(1d0+4d0*(a0/mag))+1d0)
       external_flux=boost*external
    endif
    rho=0d0
    do f=1,mesh%nface
       call composite_face_gradient(mesh,p,gradient,f,vector)
       vector=-vector+external;mag=sqrt(sum(vector**2))
       if(recenter)then
          normal_flux=-external_flux(mesh%axis(f))
          if(mag>0d0)then
             boost=2d0*(a0/mag)/(sqrt(1d0+4d0*(a0/mag))+1d0)
             normal_flux=boost*vector(mesh%axis(f))+normal_flux
          endif
          term=-(mesh%area(f)*normal_flux/fourpi)
       else
          if(mag==0d0)cycle
          boost=2d0*(a0/mag)/(sqrt(1d0+4d0*(a0/mag))+1d0)
          term=-(mesh%area(f)*boost*vector(mesh%axis(f))/fourpi)
       endif
       l=mesh%left(f);r=mesh%right(f)
       if(l<=mesh%n)rho(l)=rho(l)+term
       if(r<=mesh%n)rho(r)=rho(r)-term
    enddo
    rho=rho/mesh%volume
    ierr=0
    if(.not.all(ieee_is_finite(rho)))ierr=2
  end subroutine

  subroutine composite_phantom(mesh,p,a0,fourpi,external,rho,ierr,exchange)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::p(:),a0,fourpi,external(3)
    real(dp),intent(out)::rho(:)
    integer,intent(out)::ierr
    type(composite_exchange_t),optional,intent(in)::exchange
    real(dp),allocatable::gradient(:,:),potential(:,:)
    ierr=1
    if(.not.collective_valid(exchange,size(rho)==mesh%n))return
    if(.not.collective_valid(exchange,a0>0d0.and.fourpi>0d0.and.all(ieee_is_finite([a0,fourpi,external]))))return
    if(present(exchange))then
       call face_fields(mesh,p,potential,gradient,ierr,exchange)
       if(.not.collective_valid(exchange,ierr==0))then
          ierr=1;return
       endif
       call phantom_divergence(mesh,potential(1,:),gradient,rho,a0,fourpi,external,ierr)
       if(.not.collective_valid(exchange,ierr==0))ierr=2
    else
       allocate(gradient(3,mesh%n))
       call slopes_field(mesh,p,gradient,ierr)
       if(ierr/=0)return
       call phantom_divergence(mesh,p,gradient,rho,a0,fourpi,external,ierr)
    endif
  end subroutine

#ifdef QH_BASE_FFT
  subroutine init_base_inverse(mesh,pc,ierr,exchange)
    type(composite_mesh_t),intent(in)::mesh
    type(base_inverse_t),intent(inout)::pc
    integer,intent(out)::ierr
    type(composite_exchange_t),optional,intent(in)::exchange
    integer::i,j,k,n,lev,idx(3),stat,planes,start
#ifndef WITHOUTMPI
    integer::env_status,rank,nrank,selected_count
    integer(c_intptr_t)::local_planes,first_plane,local_size
    character(len=8)::fft_mode
#endif
    real(dp)::dx,offset(3)
    real(dp),allocatable::wave(:)
    ierr=5
    if(.not.collective_valid(exchange,allocated(mesh%center).and.allocated(mesh%level)))return
    if(mesh%box<=0d0.or..not.ieee_is_finite(mesh%box))return
    lev=int(composite_global_extreme(exchange,real(minval(mesh%level),dp),minimum=.true.))
    ! The leaf count uses default integers and must cover the coarsest cube.
    if(lev<1.or.lev>(bit_size(mesh%n)-2)/3)return
    n=2**lev
    dx=mesh%box/n
    planes=n;start=0
#ifndef WITHOUTMPI
    if(present(exchange))then
       if(exchange%active)then
          call get_environment_variable('RAR_QUMOND_MPI_FFT',fft_mode,status=env_status)
          if(.not.collective_valid(exchange,env_status==1.or. &
               (env_status==0.and.(fft_mode=='0'.or.fft_mode=='1'))))return
          pc%distributed=env_status==0.and.fft_mode=='1'
          call MPI_Comm_size(exchange%comm,nrank,stat)
          if(stat/=MPI_SUCCESS)return
          selected_count=int(composite_global_sum(exchange,merge(1d0,0d0,pc%distributed)))
          if(selected_count/=0.and.selected_count/=nrank)return
          call get_environment_variable('RAR_QUMOND_SPARSE_FFT',fft_mode,status=env_status)
          if(.not.collective_valid(exchange,env_status==1.or. &
               (env_status==0.and.(fft_mode=='0'.or.fft_mode=='1'))))return
          pc%sparse=env_status==0.and.fft_mode=='1'
          selected_count=int(composite_global_sum(exchange,merge(1d0,0d0,pc%sparse)))
          if(selected_count/=0.and.(selected_count/=nrank.or..not.pc%distributed))return
          if(pc%distributed)then
             call fftw_mpi_init()
             local_size=fftw_mpi_local_size_3d(int(n,c_intptr_t),int(n,c_intptr_t), &
                  int(n/2+1,c_intptr_t),exchange%comm,local_planes,first_plane)
             planes=int(local_planes)
             pc%slab_planes=planes
             if(planes>0)start=int(first_plane)
             call MPI_Comm_rank(exchange%comm,rank,stat)
             if(stat/=MPI_SUCCESS)return
             allocate(pc%slab_counts(nrank),pc%slab_offsets(nrank),pc%packed(max(1,n*n*planes)), &
                  pc%slab(max(1,2*int(local_size))),stat=stat)
             if(.not.collective_valid(exchange,stat==0))return
             call MPI_Allgather(n*n*planes,1,MPI_INTEGER,pc%slab_counts,1,MPI_INTEGER,exchange%comm,stat)
             if(stat/=MPI_SUCCESS)return
             pc%slab_offsets(1)=0
             do i=2,nrank
                pc%slab_offsets(i)=pc%slab_offsets(i-1)+pc%slab_counts(i-1)
             enddo
             if(.not.collective_valid(exchange,sum(pc%slab_counts)==n**3.and. &
                  (planes==0.or.pc%slab_offsets(rank+1)==n*n*start)))return
          endif
       endif
    endif
#endif
    allocate(pc%cube(0:n-1,0:n-1,0:n-1),pc%green(0:n/2,0:n-1,0:planes-1), &
         pc%parent(3,mesh%n),pc%neighbor(3,mesh%n),pc%fraction(3,mesh%n), &
         pc%lap(mesh%n),wave(0:n-1),stat=stat)
    if(.not.collective_valid(exchange,stat==0))return
    pc%cube=0d0
    do i=1,mesh%n
       idx=floor(mesh%center(:,i)/dx)
       if(any(idx<0).or.any(idx>=n))exit
       pc%parent(:,i)=idx
       ! The prolongation stencil depends only on the geometry of this solve.
       if(mesh%width(i)/=dx)then
          offset=mesh%center(:,i)/dx-real(idx,dp)-0.5d0
          pc%neighbor(:,i)=modulo(idx+merge(1,-1,offset>=0d0),n)
          pc%fraction(:,i)=abs(offset)
       endif
       pc%cube(idx(1),idx(2),idx(3))=pc%cube(idx(1),idx(2),idx(3))+mesh%volume(i)/dx**3
    enddo
    if(.not.collective_valid(exchange,i>mesh%n))return
    call sum_base_grid(pc%cube,exchange,stat)
    if(stat/=0)return
    if(maxval(abs(pc%cube-1d0))>1d-10)return
    do i=0,n-1
       wave(i)=4d0*(sin(acos(-1d0)*i/n)/dx)**2
    enddo
    ! FFTW has unnormalised transforms. The operator in Arnoldi is -L.
    pc%green=0d0
    do k=0,planes-1
       do j=0,n-1
          do i=0,n/2
             if(i+j+k+start/=0)pc%green(i,j,k)=1d0/((wave(i)+wave(j)+wave(k+start))*real(n,dp)**3)
          enddo
       enddo
    enddo
#ifndef WITHOUTMPI
    if(pc%distributed)then
       if(pc%sparse)then
          call init_fft_route(mesh,pc,n,dx,exchange,stat)
          if(stat/=0)return
       endif
       ! MPI real transforms pad the fastest axis on every local row.
       allocate(pc%spectrum(max(1,int(local_size)),1,1),stat=stat)
       if(.not.collective_valid(exchange,stat==0))return
       pc%forward=fftw_mpi_plan_dft_r2c_3d(int(n,c_intptr_t),int(n,c_intptr_t),int(n,c_intptr_t), &
            pc%slab,pc%spectrum,exchange%comm,FFTW_ESTIMATE)
       if(.not.collective_valid(exchange,c_associated(pc%forward)))return
       pc%backward=fftw_mpi_plan_dft_c2r_3d(int(n,c_intptr_t),int(n,c_intptr_t),int(n,c_intptr_t), &
            pc%spectrum,pc%slab,exchange%comm,FFTW_ESTIMATE)
       if(.not.collective_valid(exchange,c_associated(pc%backward)))return
       ierr=0
       return
    endif
#endif
    allocate(pc%spectrum(0:n/2,0:n-1,0:n-1),stat=stat)
    if(.not.collective_valid(exchange,stat==0))return
    pc%forward=fftw_plan_dft_r2c_3d(n,n,n,pc%cube,pc%spectrum,FFTW_ESTIMATE)
    if(.not.collective_valid(exchange,c_associated(pc%forward)))return
    pc%backward=fftw_plan_dft_c2r_3d(n,n,n,pc%spectrum,pc%cube,FFTW_ESTIMATE)
    if(.not.collective_valid(exchange,c_associated(pc%backward)))return
    ierr=0
  end subroutine

  subroutine base_correction(mesh,pc,v,z,ierr,exchange)
    type(composite_mesh_t),intent(in)::mesh
    type(base_inverse_t),intent(inout)::pc
    real(dp),intent(in)::v(:)
    real(dp),intent(out)::z(:)
    integer,intent(out)::ierr
    type(composite_exchange_t),optional,intent(in)::exchange
    integer::n,i,idx(3),nb(3)
    real(dp)::dx,t(3),a(3)
    n=size(pc%cube,1);dx=mesh%box/n
#ifndef WITHOUTMPI
    if(pc%sparse)then
       call clear_fft_cells(pc%route,pc%cube)
    else
#endif
       pc%cube=0d0
#ifndef WITHOUTMPI
    endif
#endif
    do i=1,mesh%n
       idx=pc%parent(:,i)
       pc%cube(idx(1),idx(2),idx(3))=pc%cube(idx(1),idx(2),idx(3))+v(i)*mesh%volume(i)
    enddo
#ifndef WITHOUTMPI
    if(.not.pc%sparse)pc%cube=pc%cube/dx**3
    if(pc%distributed)then
       call distributed_base_inverse(pc,n,dx**3,exchange,ierr)
       if(ierr/=0)return
    else
#else
       pc%cube=pc%cube/dx**3
#endif
       call sum_base_grid(pc%cube,exchange,ierr)
       if(ierr/=0)return
       call fftw_execute_dft_r2c(pc%forward,pc%cube,pc%spectrum)
       pc%spectrum=pc%spectrum*pc%green
       call fftw_execute_dft_c2r(pc%backward,pc%spectrum,pc%cube)
#ifndef WITHOUTMPI
    endif
#endif
    ! Interpolate between periodic base-cell centres, including across seams.
    do i=1,mesh%n
       idx=pc%parent(:,i)
       if(mesh%width(i)==dx)then
          z(i)=pc%cube(idx(1),idx(2),idx(3))
       else
          nb=pc%neighbor(:,i)
          t=pc%fraction(:,i);a=1d0-t
          associate(p=>pc%cube,x=>idx(1),y=>idx(2),k=>idx(3),xx=>nb(1),yy=>nb(2),kk=>nb(3))
            z(i)=a(3)*(a(2)*(a(1)*p(x,y,k)+t(1)*p(xx,y,k))+t(2)*(a(1)*p(x,yy,k)+t(1)*p(xx,yy,k))) &
                +t(3)*(a(2)*(a(1)*p(x,y,kk)+t(1)*p(xx,y,kk))+t(2)*(a(1)*p(x,yy,kk)+t(1)*p(xx,yy,kk)))
          end associate
       endif
    enddo
#ifdef QUMOND_CHEB8
    ! Use a fixed fourth-kind Chebyshev polynomial on [0,2]. This interval
    ! is motivated by the uniform grid. Coarse-fine slope corrections can
    ! break symmetry, so only the original residual determines convergence.
    ! The first correction equals the damped Jacobi baseline.
    block
      real(dp),allocatable :: delta(:)
      integer :: j
      allocate(delta(mesh%n))
      delta=0d0
      do j=1,8
         call composite_apply(mesh,z,pc%lap,ierr,exchange)
         if(ierr/=0)return
         delta=((2*j-3)*delta+2d0*(2*j-1)*((v+pc%lap)/pc%diagonal))/(2*j+1)
         z=z+delta
      enddo
    end block
#else
    ! One fixed damped Jacobi correction for v-(-L)z on the actual leaf mesh.
    call composite_apply(mesh,z,pc%lap,ierr,exchange)
    if(ierr/=0)return
    z=z+(2d0/3d0)*(v+pc%lap)/pc%diagonal
#endif
  end subroutine

#ifndef WITHOUTMPI
  subroutine init_fft_route(mesh,pc,n,dx,exchange,ierr)
    type(composite_mesh_t),intent(in)::mesh
    type(base_inverse_t),intent(inout)::pc
    integer,intent(in)::n
    real(dp),intent(in)::dx
    type(composite_exchange_t),intent(in)::exchange
    integer,intent(out)::ierr
    logical,allocatable::needed(:)
    integer,allocatable::request(:)
    integer::nr,i,j,k,d,slot,idx(3),lo,hi,ns,nrouted,stat
    ierr=1
    nr=size(pc%slab_counts)
    ! Include the same periodic corners used by trilinear interpolation,
    ! even when this rank contributes no volume to those base cells.
    allocate(needed(n**3),stat=stat)
    if(.not.collective_valid(exchange,stat==0))return
    needed=.false.
    do i=1,mesh%n
       do j=0,merge(0,7,mesh%width(i)==dx)
          idx=pc%parent(:,i)
          do d=1,3
             if(btest(j,d-1))idx(d)=pc%neighbor(d,i)
          enddo
          needed(1+idx(1)+n*(idx(2)+n*idx(3)))=.true.
       enddo
    enddo
    ns=count(needed)
    associate(r=>pc%route)
      allocate(r%to_count(nr),r%to_start(nr),r%from_count(nr),r%from_start(nr), &
           r%grid_index(ns),request(max(1,ns)),r%local(max(1,ns)),stat=stat)
      if(.not.collective_valid(exchange,stat==0))return
      slot=0
      do j=1,nr
         lo=pc%slab_offsets(j)
         hi=lo+pc%slab_counts(j)
         r%to_start(j)=slot
         do k=lo+1,hi
            if(.not.needed(k))cycle
            slot=slot+1
            r%grid_index(slot)=k
            request(slot)=k-lo
         enddo
         r%to_count(j)=slot-r%to_start(j)
      enddo
      deallocate(needed)
      if(.not.collective_valid(exchange,slot==ns))return
      call MPI_Alltoall(r%to_count,1,MPI_INTEGER,r%from_count,1,MPI_INTEGER,exchange%comm,stat)
      if(stat/=MPI_SUCCESS)return
      if(.not.collective_valid(exchange,sum(int(r%from_count,int64))<=huge(1)))return
      nrouted=sum(r%from_count)
      r%from_start(1)=0
      do j=2,nr
         r%from_start(j)=r%from_start(j-1)+r%from_count(j-1)
      enddo
      allocate(r%slab_index(max(1,nrouted)),r%remote(max(1,nrouted)),stat=stat)
      if(.not.collective_valid(exchange,stat==0))return
      call MPI_Alltoallv(request,r%to_count,r%to_start,MPI_INTEGER,r%slab_index, &
           r%from_count,r%from_start,MPI_INTEGER,exchange%comm,stat)
      if(stat/=MPI_SUCCESS)return
      if(.not.collective_valid(exchange,all(r%slab_index(:nrouted)>0.and. &
           r%slab_index(:nrouted)<=n*n*pc%slab_planes)))return
      write(*,'(A,4(1X,I0))') 'RAR_QUMOND_SPARSE_FFT_V1',n,ns,nrouted,n*n*pc%slab_planes
    end associate
    ierr=0
  end subroutine

  ! Flat indices follow Fortran array order with the first coordinate fastest.
  subroutine clear_fft_cells(r,cube)
    type(fft_route_t),intent(in)::r
    real(dp),intent(inout)::cube(*)
    integer::j
    do j=1,size(r%grid_index)
       cube(r%grid_index(j))=0d0
    enddo
  end subroutine

  subroutine restrict_fft_cells(r,cube,volume,slab,comm,ierr)
    type(fft_route_t),intent(inout)::r
    real(dp),intent(in)::cube(*),volume
    real(dp),intent(out)::slab(:)
    integer,intent(in)::comm
    integer,intent(out)::ierr
    integer::j,k
    do j=1,size(r%grid_index)
       r%local(j)=cube(r%grid_index(j))/volume
    enddo
    call MPI_Alltoallv(r%local,r%to_count,r%to_start,MPI_DOUBLE_PRECISION,r%remote, &
         r%from_count,r%from_start,MPI_DOUBLE_PRECISION,comm,ierr)
    if(ierr/=MPI_SUCCESS)return
    ! Add in source-rank order if a base cell spans multiple AMR domains.
    slab=0d0
    do j=1,sum(r%from_count)
       k=r%slab_index(j)
       slab(k)=slab(k)+r%remote(j)
    enddo
  end subroutine

  subroutine return_fft_cells(r,cube,slab,comm,ierr)
    type(fft_route_t),intent(inout)::r
    real(dp),intent(inout)::cube(*)
    real(dp),intent(in)::slab(:)
    integer,intent(in)::comm
    integer,intent(out)::ierr
    integer::j
    do j=1,sum(r%from_count)
       r%remote(j)=slab(r%slab_index(j))
    enddo
    call MPI_Alltoallv(r%remote,r%from_count,r%from_start,MPI_DOUBLE_PRECISION,r%local, &
         r%to_count,r%to_start,MPI_DOUBLE_PRECISION,comm,ierr)
    if(ierr/=MPI_SUCCESS)return
    do j=1,size(r%grid_index)
       cube(r%grid_index(j))=r%local(j)
    enddo
  end subroutine

  subroutine distributed_base_inverse(pc,n,volume,exchange,ierr)
    type(base_inverse_t),intent(inout)::pc
    integer,intent(in)::n
    real(dp),intent(in)::volume
    type(composite_exchange_t),intent(in)::exchange
    integer,intent(out)::ierr
    integer::i,j,k,row,padded,offset,number
    if(pc%sparse)then
       call restrict_fft_cells(pc%route,pc%cube,volume,pc%packed,exchange%comm,ierr)
    else
       call MPI_Reduce_scatter(pc%cube,pc%packed,pc%slab_counts,MPI_DOUBLE_PRECISION,MPI_SUM,exchange%comm,ierr)
    endif
    if(ierr/=MPI_SUCCESS)return
    pc%slab=0d0
    padded=2*(n/2+1)
    do row=0,n*pc%slab_planes-1
       pc%slab(row*padded+1:row*padded+n)=pc%packed(row*n+1:(row+1)*n)
    enddo
    call fftw_mpi_execute_dft_r2c(pc%forward,pc%slab,pc%spectrum)
    offset=0
    do k=0,pc%slab_planes-1
       do j=0,n-1
          do i=0,n/2
             offset=offset+1
             pc%spectrum(offset,1,1)=pc%spectrum(offset,1,1)*pc%green(i,j,k)
          enddo
       enddo
    enddo
    call fftw_mpi_execute_dft_c2r(pc%backward,pc%spectrum,pc%slab)
    do row=0,n*pc%slab_planes-1
       pc%packed(row*n+1:(row+1)*n)=pc%slab(row*padded+1:row*padded+n)
    enddo
    if(pc%sparse)then
       call return_fft_cells(pc%route,pc%cube,pc%packed,exchange%comm,ierr)
       return
    endif
    number=n*n*pc%slab_planes
    call MPI_Allgatherv(pc%packed,number,MPI_DOUBLE_PRECISION,pc%cube,pc%slab_counts,pc%slab_offsets, &
         MPI_DOUBLE_PRECISION,exchange%comm,ierr)
  end subroutine
#endif

  ! The base density is replicated only for the geometry check and the
  ! serial FFT path. The Krylov vectors and leaf operator stay distributed.
  subroutine sum_base_grid(cube,exchange,ierr)
    real(dp),intent(inout)::cube(:,:,:)
    type(composite_exchange_t),optional,intent(in)::exchange
    integer,intent(out)::ierr
    ierr=0
#ifndef WITHOUTMPI
    if(.not.present(exchange))return
    if(.not.exchange%active)return
    call MPI_Allreduce(MPI_IN_PLACE,cube,size(cube),MPI_DOUBLE_PRECISION,MPI_SUM,exchange%comm,ierr)
#endif
  end subroutine
#endif

  subroutine composite_solve(mesh,rhs,x,rtol,maxiter,restart,iterations,relative_residual,ierr,fft_base,exchange)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::rhs(:),rtol
    real(dp),intent(inout)::x(:)
    integer,intent(in)::maxiter,restart
    integer,intent(out)::iterations,ierr
    real(dp),intent(out)::relative_residual
    logical,optional,intent(in)::fft_base
    type(composite_exchange_t),optional,intent(in)::exchange
    type(base_inverse_t)::pc
    if(present(fft_base))pc%enabled=fft_base
    call solve_gmres(mesh,rhs,x,rtol,maxiter,restart,iterations,relative_residual,ierr,pc,exchange)
  end subroutine

  subroutine destroy_base_inverse(pc)
    type(base_inverse_t),intent(inout) :: pc
#ifdef QH_BASE_FFT
    if(c_associated(pc%forward))call fftw_destroy_plan(pc%forward)
    if(c_associated(pc%backward))call fftw_destroy_plan(pc%backward)
#endif
  end subroutine destroy_base_inverse

  ! The two sources differ, but the mesh and the linear operator are identical.
  ! Keep the diagonal and FFT setup local to this evaluation of both fields.
  subroutine composite_solve_qumond(mesh,rhs,volume,pn,pq,have_q_guess,phantom, &
       fourpi,a0,external,iterations,residual,balance,failure,fft_base,exchange)
    type(composite_mesh_t),intent(in) :: mesh
    real(dp),intent(inout) :: rhs(:),pn(:),pq(:)
    real(dp),intent(in) :: volume,fourpi,a0,external(3)
    logical,intent(in) :: have_q_guess,fft_base
    real(dp),intent(out) :: phantom(:),residual(2),balance
    integer,intent(out) :: iterations(2)
    character(len=*),intent(out) :: failure
    type(composite_exchange_t),optional,intent(in) :: exchange
    type(base_inverse_t) :: pc
    integer :: ierr

    failure=''
    pc%enabled=fft_base
    call solve_gmres(mesh,rhs,pn,1d-9,1200,40,iterations(1),residual(1),ierr,pc,exchange)
    if(ierr/=0)then
       failure='Newtonian solve did not converge'
       if(ierr==5)failure='FFT preconditioner unavailable or invalid base geometry'
       return
    endif
    call composite_phantom(mesh,pn,a0,fourpi,external,phantom,ierr,exchange)
    if(ierr/=0)then
       failure='phantom source'
       return
    endif
    balance=abs(composite_global_sum(exchange,sum(phantom*mesh%volume)))
    balance=balance/max(composite_global_sum(exchange,sum(abs(phantom)*mesh%volume)),tiny(1d0))
    if(balance>1d-12)then
       failure='phantom flux is not conservative'
       return
    endif
    rhs=rhs+fourpi*phantom
    rhs=rhs-composite_global_sum(exchange,sum(rhs*mesh%volume))/volume
    if(.not.have_q_guess)pq=pn
    call solve_gmres(mesh,rhs,pq,1d-9,1200,40,iterations(2),residual(2),ierr,pc,exchange)
    if(ierr/=0)failure='QUMOND solve did not converge'
    if(ierr==5)failure='FFT preconditioner unavailable or invalid base geometry'
  end subroutine composite_solve_qumond

  ! Restarted right-preconditioned GMRES for L phi = rhs on the
  ! volume-weighted zero-mean space. Both fixed right preconditioners
  ! leave the face operator, source compatibility and true residual intact.
  ! Success requires the independently recomputed, unpreconditioned residual.
  subroutine solve_gmres(mesh,rhs,x,rtol,maxiter,restart,iterations,relative_residual,ierr,pc,exchange)
    type(base_inverse_t),intent(inout)::pc
    type(composite_exchange_t),optional,intent(in)::exchange
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::rhs(:),rtol
    real(dp),intent(inout)::x(:)
    integer,intent(in)::maxiter,restart
    integer,intent(out)::iterations,ierr
    real(dp),intent(out)::relative_residual
    real(dp),allocatable::v(:,:),h(:,:),cs(:),sn(:),g(:),y(:),b(:),r(:),w(:)
    real(dp)::bnorm,beta,hn,entry,tmp,radius,volume_sum,mean_rhs
    integer::n,m,f,l,rr,i,j,k,status
    logical::happy,profile
    character(1)::profile_flag
    integer::profile_status
    integer,parameter::precondition_time=1,operator_time=2,orthogonalization_time=3
    integer(int64)::profile_start,phase_start,tick,rate,profile_ticks(3)
    call get_environment_variable('RAR_QUMOND_GMRES_PROFILE',profile_flag,status=profile_status)
    profile=profile_status==0.and.profile_flag=='1'
    if(profile)then
       call system_clock(profile_start,rate)
       profile=rate>0
       profile_ticks=0
    endif
    ierr=1;iterations=0;relative_residual=huge(1d0)
    n=mesh%n;m=min(restart,maxiter)
    if(.not.collective_valid(exchange,n>=0.and.size(rhs)==n.and.size(x)==n.and.m>=1.and. &
         rtol>0d0.and.rtol<1d0.and.ieee_is_finite(rtol).and. &
         all(ieee_is_finite(rhs)).and.all(ieee_is_finite(x))))return
    allocate(b(n),r(n),w(n))
    volume_sum=composite_global_sum(exchange,sum(mesh%volume))
    if(volume_sum<=0d0.or..not.ieee_is_finite(volume_sum))return
    b=-rhs;bnorm=weighted_norm(b)
    if(.not.ieee_is_finite(bnorm))return
    mean_rhs=composite_global_sum(exchange,sum(b*mesh%volume))/volume_sum
    if(abs(mean_rhs)*sqrt(volume_sum)>1d-12*bnorm)then
       ierr=4;return ! Incompatible periodic source must be fixed by caller.
    endif
    call project(b);bnorm=weighted_norm(b)
    if(bnorm==0d0)then
       x=0d0;relative_residual=0d0;ierr=0;return
    endif
    if(.not.allocated(pc%diagonal))then
       allocate(pc%diagonal(n))
       pc%diagonal=0d0
       do f=1,mesh%nface
          l=mesh%left(f);rr=mesh%right(f)
          entry=mesh%area(f)/mesh%distance(f)
          if(l<=n)pc%diagonal(l)=pc%diagonal(l)+entry
          if(rr<=n)pc%diagonal(rr)=pc%diagonal(rr)+entry
       enddo
       pc%diagonal=pc%diagonal/mesh%volume
       if(.not.collective_valid(exchange,all(pc%diagonal>0d0).and.all(ieee_is_finite(pc%diagonal))))return
       if(pc%enabled)then
#ifdef QH_BASE_FFT
          if(profile)call system_clock(phase_start)
          call init_base_inverse(mesh,pc,status,exchange)
          if(status/=0)then
             ierr=5;return
          endif
          if(profile)then
             call system_clock(tick)
             write(*,'(A,1X,I0,1X,ES24.16E3)') 'RAR_QUMOND_FFT_SETUP_V1',n, &
                  real(tick-phase_start,dp)/real(rate,dp)
          endif
#else
          ierr=5;return
#endif
       endif
    endif
    call project(x)
    call composite_apply(mesh,x,w,status,exchange)
    if(status/=0)return
    r=b+w
    do
       beta=weighted_norm(r);relative_residual=beta/bnorm
       if(.not.ieee_is_finite(relative_residual))return
       if(relative_residual<=rtol)then
          if(profile.and.iterations>0)then
             call system_clock(tick)
             write(*,'(A,2(1X,I0),4(1X,ES24.16E3))') 'RAR_QUMOND_GMRES_PROFILE_V1',n,iterations, &
                  real(tick-profile_start,dp)/real(rate,dp),real(profile_ticks,dp)/real(rate,dp)
          endif
          ierr=0;return
       endif
       if(iterations>=maxiter)then
          ierr=2;return
       endif
       call project(r);beta=weighted_norm(r)
       if(beta<=tiny(1d0))then
          ierr=3;return
       endif
       if(.not.allocated(v))allocate(v(n,m+1),h(m+1,m),cs(m),sn(m),g(m+1),y(m))
       h=0d0;g=0d0;g(1)=beta;v(:,1)=r/beta;k=0
       do j=1,min(m,maxiter-iterations)
          ! Reuse the residual vector after seeding the Arnoldi basis.
          call precondition(v(:,j),r,status)
          if(status/=0)return
          if(profile)call system_clock(phase_start)
          call composite_apply(mesh,r,w,status,exchange)
          if(profile)call charge(operator_time)
          if(status/=0)return
          w=-w;call project(w)
          call orthogonalize(w,v(:,:j),h(:j,j),status)
          if(status/=0)return
          hn=weighted_norm(w);h(j+1,j)=hn;happy=hn<=tiny(1d0)
          if(.not.happy)v(:,j+1)=w/hn
          do i=1,j-1
             tmp=cs(i)*h(i,j)+sn(i)*h(i+1,j)
             h(i+1,j)=-sn(i)*h(i,j)+cs(i)*h(i+1,j);h(i,j)=tmp
          enddo
          radius=sqrt(h(j,j)**2+h(j+1,j)**2)
          if(radius<=tiny(1d0).or..not.ieee_is_finite(radius))then
             ierr=3;return
          endif
          cs(j)=h(j,j)/radius;sn(j)=h(j+1,j)/radius
          h(j,j)=radius;h(j+1,j)=0d0
          g(j+1)=-sn(j)*g(j);g(j)=cs(j)*g(j)
          iterations=iterations+1;k=j
          if(abs(g(j+1))/bnorm<=rtol.or.happy)exit
       enddo
       y=0d0
       do i=k,1,-1
          if(abs(h(i,i))<=tiny(1d0))then
             ierr=3;return
          endif
          y(i)=(g(i)-dot_product(h(i,i+1:k),y(i+1:k)))/h(i,i)
       enddo
       ! A fixed linear preconditioner commutes with forming the weighted sum.
       ! Apply it once here to avoid retaining a second Krylov basis.
       w=matmul(v(:,1:k),y(1:k))
       call precondition(w,r,status)
       if(status/=0)return
       x=x+r;call project(x)
       if(.not.collective_valid(exchange,all(ieee_is_finite(x))))return
       call composite_apply(mesh,x,w,status,exchange)
       if(status/=0)return
       r=b+w
    enddo
  contains
    ! Two classical Gram-Schmidt passes each reduce one vector of coefficients.
    ! Work in cell blocks to reuse the locally weighted image across the basis.
    subroutine orthogonalize(image,basis,coefficients,info)
      real(dp),intent(inout)::image(:)
      real(dp),intent(in)::basis(:,:)
      real(dp),intent(out)::coefficients(:)
      integer,intent(out)::info
      integer,parameter::block_size=1024
      real(dp)::weighted(block_size),projection(size(coefficients))
      integer::first,last,count,pass,column
      if(profile)call system_clock(phase_start)
      info=0;coefficients=0d0
      do pass=1,2
         projection=0d0
         do first=1,size(image),block_size
            last=min(first+block_size-1,size(image))
            count=last-first+1
            weighted(:count)=image(first:last)*mesh%volume(first:last)
            do column=1,size(coefficients)
               projection(column)=projection(column)+dot_product(basis(first:last,column),weighted(:count))
            enddo
         enddo
#ifndef WITHOUTMPI
         if(present(exchange))then
            if(exchange%active)then
               call MPI_Allreduce(MPI_IN_PLACE,projection,size(projection),MPI_DOUBLE_PRECISION,MPI_SUM,exchange%comm,info)
               if(info/=MPI_SUCCESS)return
            endif
         endif
#endif
         coefficients=coefficients+projection
         do first=1,size(image),block_size
            last=min(first+block_size-1,size(image))
            do column=1,size(coefficients)
               image(first:last)=image(first:last)-projection(column)*basis(first:last,column)
            enddo
         enddo
      enddo
      if(profile)call charge(orthogonalization_time)
    end subroutine

    subroutine precondition(input,output,info)
      real(dp),intent(in)::input(:)
      real(dp),intent(out)::output(:)
      integer,intent(out)::info
      if(profile)call system_clock(phase_start)
      info=0
#ifdef QH_BASE_FFT
      if(pc%enabled)then
         call base_correction(mesh,pc,input,output,info,exchange)
         if(info/=0)return
      else
         output=input/pc%diagonal
      endif
#else
      output=input/pc%diagonal
#endif
      call project(output)
      if(profile)call charge(precondition_time)
    end subroutine

    subroutine charge(section)
      integer,intent(in)::section
      call system_clock(tick)
      profile_ticks(section)=profile_ticks(section)+tick-phase_start
    end subroutine
    subroutine project(q)
      real(dp),intent(inout)::q(:)
      q=q-composite_global_sum(exchange,sum(q*mesh%volume))/volume_sum
    end subroutine
    real(dp) function weighted_norm(q) result(norm)
      real(dp),intent(in)::q(:)
      norm=sqrt(composite_global_sum(exchange,sum(mesh%volume*q*q)))
    end function
  end subroutine solve_gmres

end module qumond_composite
