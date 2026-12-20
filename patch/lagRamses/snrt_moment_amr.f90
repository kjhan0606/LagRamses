! Conservative M_N transport on the actual RAMSES leaf/halo maps.
! Persistent state remains compact; angular work is one small tile.
module snrt_moment_amr
  use amr_commons
  use snrt_moment_transport
  use snrt_moment_dispatch
  use snrt_amr_topology
  use snrt_state, only: snrt_state_get_slot,snrt_state_sync_level
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifndef WITHOUTMPI
  use mpi_mod
#endif
#include "amr_index.h"
  implicit none
  private
  type,public :: mn_amr_mesh
     integer :: level=0,nleaf=0,nowned=0,nall=0,has_coarse=0,nfield=0
     integer,allocatable :: cells(:),slots(:),kind(:,:),neighbor(:,:),owner(:,:),cell_map(:)
     real(dp) :: dx=0
     real(dp),allocatable :: width(:),volume(:)
  end type
  public :: mn_amr_prepare,mn_amr_advance,mn_collective_status,mn_amr_active_groups
contains
  subroutine mn_collective_status(status)
    integer,intent(inout) :: status
#ifndef WITHOUTMPI
    integer :: global,info,ignored
    call MPI_ALLREDUCE(status,global,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(info/=0)call MPI_ABORT(MPI_COMM_WORLD,info,ignored)
    status=global
#endif
  end subroutine

  subroutine mn_amr_active_groups(state,active_groups,second_state)
    real(dp),intent(in) :: state(:,:,:)
    integer,intent(out) :: active_groups(:)
    real(dp),optional,intent(in) :: second_state(:,:,:)
    integer :: g,ng
#ifndef WITHOUTMPI
    integer :: global(size(active_groups)),info,ignored
#endif
    ng=size(state,2)
!$omp parallel do schedule(static)
    do g=1,ng
       active_groups(g)=merge(1,0,any(state(:,g,:)/=0d0))
       if(present(second_state))active_groups(ng+g)=merge(1,0,any(second_state(:,g,:)/=0d0))
    enddo
!$omp end parallel do
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(active_groups,global,size(active_groups),MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(info/=0)call MPI_ABORT(MPI_COMM_WORLD,info,ignored)
    active_groups=global
#endif
  end subroutine

  subroutine mn_amr_prepare(lev,mesh,ierr)
    integer,intent(in) :: lev
    type(mn_amr_mesh),intent(out) :: mesh
    integer,intent(out) :: ierr
    integer,allocatable :: cells(:),slots(:),neighbors(:,:),map(:),allcells(:)
    integer :: interfaces,nc,i,f,j,n,grid,child,cell,extra,unused,newslots,owner
    mesh%level=lev
    mesh%dx=boxlen/dble(icoarse_max-icoarse_min+1)*.5d0**lev
    call snrt_amr_build_same_level_neighbors(lev,cells,slots,neighbors,nc,interfaces)
    mesh%nleaf=nc;ierr=0
    allocate(mesh%kind(6,nc),mesh%neighbor(6,nc),mesh%owner(6,nc))
    if(nc>0)mesh%kind=snrt_face_kind
    if(nc>0)then
       if(any(mesh%kind==SNRT_FACE_FINE_TO_COARSE))mesh%has_coarse=1
       if(any(mesh%kind==SNRT_FACE_UNMAPPED))then
          write(*,*)'M_N unmapped faces rank/count=',myid,count(mesh%kind==SNRT_FACE_UNMAPPED)
          ierr=1
       endif
    endif
    call mn_collective_status(mesh%has_coarse)
    if(mesh%has_coarse/=0.and.lev<=1)ierr=1
    call mn_collective_status(ierr)
    if(ierr/=0)return
    extra=0
    if(mesh%has_coarse/=0)then
       call snrt_state_sync_level(lev-1,unused,newslots)
       grid=headl(myid,lev-1)
       do while(grid>0)
          do child=1,twotondim
             if(son(ICELL_OF(grid,child))==0)extra=extra+1
          enddo
          grid=next(grid)
       enddo
    endif
    mesh%nfield=ICELL_OF(ngridmax,twotondim)
    allocate(map(mesh%nfield),allcells(nc+extra+6*nc));map=0
    n=nc;allcells(1:nc)=cells
    do i=1,nc
       map(cells(i))=i
    enddo
    if(mesh%has_coarse/=0)then
       grid=headl(myid,lev-1)
       do while(grid>0)
          do child=1,twotondim
             cell=ICELL_OF(grid,child)
             if(son(cell)/=0)cycle
             n=n+1;allcells(n)=cell;map(cell)=n
          enddo
          grid=next(grid)
       enddo
    endif
    mesh%nowned=n;mesh%neighbor=0;mesh%owner=0
    do i=1,nc
       do f=1,6
          select case(mesh%kind(f,i))
          case(SNRT_FACE_LOCAL,SNRT_FACE_MPI,SNRT_FACE_FINE_TO_COARSE)
             cell=snrt_face_cell(f,i)
             ! Local faces are encoded by the leaf-index stencil, whereas
             ! snrt_face_cell carries only interface/remote cell identities.
             if(mesh%kind(f,i)==SNRT_FACE_LOCAL)cell=cells(neighbors(f,i))
             if(cell<1.or.cell>mesh%nfield)then
                ierr=1;cycle
             endif
             owner=snrt_cell_grid_owner(cell)
             ! Only owned entries precede the appended ghost entries.
             if(map(cell)>0.and.map(cell)<=mesh%nowned)owner=myid
             if(owner<1.or.owner>ncpu)then
                write(*,*)'M_N missing cell owner rank/cell/kind=',myid,cell,mesh%kind(f,i)
                ierr=1;cycle
             endif
             mesh%owner(f,i)=owner
             j=map(cell)
             if(j==0.and.owner==myid)then
                ierr=1;cycle
             endif
             if(j==0)then
                n=n+1;j=n;allcells(n)=cell;map(cell)=n
             endif
             mesh%neighbor(f,i)=j
          case(SNRT_FACE_PHYSICAL,SNRT_FACE_COARSE_TO_FINE)
          case default
             ierr=1
          end select
       enddo
    enddo
    call mn_collective_status(ierr)
    if(ierr/=0)return
    mesh%nall=n;mesh%cells=allcells(1:n)
    call move_alloc(map,mesh%cell_map)
    allocate(mesh%slots(mesh%nowned),mesh%width(n),mesh%volume(mesh%nowned))
    mesh%width=mesh%dx
    mesh%width(nc+1:mesh%nowned)=2*mesh%dx
    do i=1,nc
       do f=1,6
          if(mesh%kind(f,i)==SNRT_FACE_FINE_TO_COARSE) &
               mesh%width(mesh%neighbor(f,i))=2*mesh%dx
       enddo
    enddo
    mesh%volume=mesh%width(1:mesh%nowned)**3
    do i=1,mesh%nowned
       mesh%slots(i)=snrt_state_get_slot(mesh%cells(i))
       if(mesh%slots(i)<1)ierr=1
    enddo
    call mn_collective_status(ierr)
  end subroutine

  subroutine mn_amr_advance(b,mesh,u,cdt,escape,projection,ierr,active_known)
    type(mn_basis),intent(in) :: b
    type(mn_amr_mesh),intent(in) :: mesh
    real(dp),intent(inout) :: u(:,:)
    real(dp),intent(in) :: cdt
    real(dp),intent(out) :: escape(:),projection(:)
    integer,intent(out) :: ierr
    integer,optional,intent(in) :: active_known
    real(dp),allocatable :: base(:,:),stage(:,:),candidate(:,:),second_base(:,:),warm(:,:),final_cache(:,:)
    type(mn_angular_replay) :: final_replay
    real(dp) :: e1(b%nm),e2(b%nm),p1(b%nm),p2(b%nm),check(b%nq),residual
    integer :: i,active_group,diagnostic(2)
    ierr=mn_bad_input;escape=0;projection=0
    if(any(shape(u)/=[b%nm,mesh%nowned]).or.size(escape)/=b%nm.or.size(projection)/=b%nm)return
    if(.not.ieee_is_finite(cdt).or.cdt<0.or.cdt/mesh%dx>1d0/12+epsilon(1d0))return
    ierr=0
    if(present(active_known))then
       active_group=active_known
    else
       active_group=0
       if(any(u/=0))active_group=1
       call mn_collective_status(active_group)
    endif
    if(active_group==0.or.cdt==0)return
    allocate(base(b%nm,mesh%nowned),stage(b%nm,mesh%nowned),candidate(b%nm,mesh%nowned),second_base(b%nm,mesh%nowned))
    if(mn_dispatch_cpu_closure())then
       allocate(warm(b%nm-1,mesh%nowned))
    else
       allocate(warm(b%nm-1,mesh%nall))
    endif
    warm=0
    call euler(u,stage,base,e1,p1,ierr)
    if(ierr/=0)then
       write(*,*)'M_N Euler stage 1 rejected level/code=',mesh%level,ierr
       return
    endif
    call euler(stage,candidate,second_base,e2,p2,ierr)
    if(ierr/=0)then
       write(*,*)'M_N Euler stage 2 rejected level/code=',mesh%level,ierr
       return
    endif
    candidate=.5d0*(base+candidate)
    allocate(final_cache(b%nm+1,mesh%nowned))
    call mn_dispatch_closure_replay(b,candidate,stage,final_cache,warm(:,1:mesh%nowned),ierr,replay=final_replay)
    call mn_collective_status(ierr)
    if(ierr/=0)then
       write(*,*)'M_N final closure rejected level/code=',mesh%level,ierr
       return
    endif
    u=candidate;escape=.5d0*(e1+e2);projection=p1+.5d0*p2
  contains
    subroutine exchange(values,reverse,status)
      real(dp),intent(inout) :: values(:,:)
      logical,intent(in) :: reverse
      integer,intent(out) :: status
      status=0
      if(ncpu<=1)return
      call snrt_halo_tile_exchange(values,mesh%level,status,reverse,mesh%cell_map)
      if(status/=0)return
      if(mesh%has_coarse/=0)call snrt_halo_tile_exchange(values,mesh%level-1,status,reverse,mesh%cell_map)
    end subroutine

    subroutine owner_closure(input,extended,cache,projected,replay,status)
      real(dp),intent(in) :: input(:,:)
      real(dp),intent(out) :: extended(:,:),cache(:,:),projected(:,:)
      type(mn_angular_replay),intent(out) :: replay
      integer,intent(out) :: status
      real(dp),allocatable :: packet(:,:)
      integer,allocatable :: slots(:)
      real(dp) :: zero_angular(b%nq)
      integer :: i,col,first,last,nq,slot,has_replay
      integer,parameter :: replay_tile=32
      ! The owner solves each physical cell once. Ghosts replay the owner's
      ! accepted dual and, for exceptional closures, its angular samples.
      ! Raw moments remain the exponent's reference, not projected moments.
      call mn_dispatch_closure_replay(b,input,projected,cache(:,1:mesh%nowned),warm,status,replay=replay)
      call mn_collective_status(status)
      if(status/=0)return
      extended(:,1:mesh%nowned)=input
      if(ncpu<=1)return
      allocate(packet(mesh%nall,2*b%nm+1))
!$omp parallel do schedule(static) private(i)
      do col=1,2*b%nm+1
         if(col<=b%nm)then
            do i=1,mesh%nowned
               packet(i,col)=input(col,i)
            enddo
         else
            do i=1,mesh%nowned
               packet(i,col)=cache(col-b%nm,i)
            enddo
         endif
         packet(mesh%nowned+1:,col)=0d0
      enddo
!$omp end parallel do
      call exchange(packet,.false.,status)
      if(status/=0)return
!$omp parallel do schedule(static)
      do i=mesh%nowned+1,mesh%nall
         extended(:,i)=packet(i,1:b%nm)
         cache(:,i)=packet(i,b%nm+1:2*b%nm+1)
      enddo
!$omp end parallel do
      allocate(slots(mesh%nall),source=0)
      slots(1:mesh%nowned)=replay%slot
      call move_alloc(slots,replay%slot)
      has_replay=merge(1,0,replay%count>0)
      call mn_collective_status(has_replay)
      if(has_replay==0)return
      zero_angular=0d0
      do i=mesh%nowned+1,mesh%nall
         if(cache(b%nm+1,i)<0d0)call mn_replay_store(replay,i,zero_angular)
      enddo
      ! Explicit angular replay is rare and never changes the physical
      ! closure. Keep its communication bounded by the angular tile.
      deallocate(packet)
      allocate(packet(mesh%nall,replay_tile))
      do first=1,b%nq,replay_tile
         last=min(b%nq,first+replay_tile-1);nq=last-first+1
!$omp parallel do schedule(static) private(i,slot)
         do col=1,nq
            packet(:,col)=0d0
            do i=1,mesh%nowned
               slot=replay%slot(i)
               if(slot>0)packet(i,col)=replay%angular(first+col-1,slot)
            enddo
         enddo
!$omp end parallel do
         call exchange(packet(:,1:nq),.false.,status)
         if(status/=0)return
!$omp parallel do schedule(static) private(slot)
         do i=mesh%nowned+1,mesh%nall
            slot=replay%slot(i)
            if(slot>0)replay%angular(first:last,slot)=packet(i,1:nq)
         enddo
!$omp end parallel do
      enddo
    end subroutine

    subroutine euler(input,output,projected_base,boundary,receipt,status)
      real(dp),intent(in) :: input(:,:)
      real(dp),intent(out) :: output(:,:),projected_base(:,:),boundary(:),receipt(:)
      integer,intent(out) :: status
      ! Keep the same quadrature and face flux formula, but submit four times
      ! more angular nodes per device transaction.  The old width of eight
      ! made each 384-node M5 sweep pay a separate allocation/copy/sync cost
      ! for every face batch; 32 remains a bounded live-kernel payload.
      integer,parameter :: angle_tile=32,field_tile=32
      real(dp),allocatable :: field(:,:),extended(:,:),cache(:,:),theta(:)
      type(mn_angular_replay) :: replay
      real(dp),allocatable :: donor(:,:,:),integrated_flux(:,:)
      real(dp),allocatable :: all_projected(:,:),left(:,:,:),right(:,:,:),geometry(:,:),face_flux(:,:)
      integer,allocatable :: faces(:,:)
      real(dp) :: angular(b%nq),moments(b%nm),flux(b%nm),mu,il,ir,signface,flow,dl,dr
      integer :: first,last,col,j,i,q,f,a,r,k,nq,component,ncol,nface,ff,fl,fi,fs,opposite,reverse_tile
      integer :: bad_component,bad_q,bad_right_cell,neighbor_left,neighbor_right,flux_error
      allocate(extended(b%nm,mesh%nall),cache(b%nm+1,mesh%nall))
      allocate(theta(mesh%nowned))
      allocate(donor(4,angle_tile,mesh%nall))
      allocate(faces(3,6*mesh%nleaf))
      if(.not.mn_dispatch_cpu_faces()) &
           allocate(left(4,angle_tile,256),right(4,angle_tile,256),geometry(5,256),face_flux(b%nm,256))
      nface=0
      do i=1,mesh%nleaf
         do f=1,6
            r=mesh%neighbor(f,i)
            select case(mesh%kind(f,i))
            case(SNRT_FACE_COARSE_TO_FINE)
               cycle
            case(SNRT_FACE_LOCAL)
               if(i>r)cycle
            case(SNRT_FACE_MPI)
               if(myid>mesh%owner(f,i))cycle
            end select
            nface=nface+1;faces(:,nface)=[i,r,f]
         enddo
      enddo
      status=0;receipt=0;boundary=0;theta=1
      if(mn_dispatch_cpu_closure())then
         call owner_closure(input,extended,cache,projected_base,replay,status)
         if(status/=0)return
      else
         allocate(field(mesh%nall,field_tile),all_projected(b%nm,mesh%nall))
         do first=1,b%nm,field_tile
            last=min(b%nm,first+field_tile-1);ncol=last-first+1
!$omp parallel do schedule(static) private(i)
            do col=1,ncol
               do i=1,mesh%nowned
                  field(i,col)=input(first+col-1,i)
               enddo
               field(mesh%nowned+1:,col)=0d0
            enddo
!$omp end parallel do
            call exchange(field(:,1:ncol),.false.,status)
            if(status/=0)then
               write(*,*)'M_N Euler moment halo rejected level/first/status=',mesh%level,first,status
               return
            endif
!$omp parallel do schedule(static)
            do i=1,mesh%nall
               extended(first:last,i)=field(i,1:ncol)
            enddo
!$omp end parallel do
         enddo
         status=0
         call mn_dispatch_closure_replay(b,extended,all_projected,cache,warm,status,replay=replay)
         call mn_collective_status(status)
         if(status/=0)then
            write(*,*)'M_N Euler moment closure rejected level/status/M0minmax=',mesh%level,status, &
                 minval(input(1,:)),maxval(input(1,:))
            return
         endif
         projected_base=all_projected(:,1:mesh%nowned)
         deallocate(all_projected)
         deallocate(field)
      endif
      ! Integrate each shared face in quadrature order before combining
      ! faces. Grouping partial cell sums by MPI owner made the otherwise
      ! identical restart transport depend on the new rank decomposition.
      allocate(integrated_flux(b%nm,nface));integrated_flux=0
      do i=1,mesh%nowned
         receipt=receipt+mesh%volume(i)*(projected_base(:,i)-input(:,i))
      enddo
      ! The same theta applies to all quadrature nodes of a cell. Coarse
      ! donors use conservative injection, as in the existing AMR interface.
      call sample_slopes_theta(b,mesh,extended,cache,replay,theta,donor)
      ! Four columns per angular node fit in the same bounded workspace
      ! subsequently used to return conservative face fluxes.
      allocate(field(mesh%nall,4*angle_tile))
      flux_error=0
      do first=1,b%nq,angle_tile
         nq=min(angle_tile,b%nq-first+1)
         call sample_slopes_tile(b,mesh,extended,cache,replay,first,nq,theta,donor)
!$omp parallel do schedule(static) private(i,k,component)
         do col=1,4*nq
            k=(col-1)/4+1;component=mod(col-1,4)+1
            do i=1,mesh%nowned
               field(i,col)=donor(component,k,i)
            enddo
            field(mesh%nowned+1:,col)=0d0
         enddo
!$omp end parallel do
         call exchange(field(:,1:4*nq),.false.,status)
         if(status/=0)then
            write(*,*)'M_N Euler angular halo rejected level/first/status=',mesh%level,first,status
            return
         endif
!$omp parallel do schedule(static) private(k)
         do i=mesh%nowned+1,mesh%nall
            do k=1,nq
               donor(:,k,i)=field(i,4*(k-1)+1:4*k)
            enddo
         enddo
!$omp end parallel do
         ! A failed local flux cannot be published. Still participate in all
         ! remaining halo exchanges so peers can finish this private stage.
         if(flux_error/=0)cycle
         if(mn_dispatch_cpu_faces())then
            call mn_dispatch_flux_cells(b,first,nq,donor,faces(:,1:nface),mesh%width,cdt*mesh%dx**2, &
                 integrated_flux,status)
         else
         do fs=1,nface,256
            fl=min(nface,fs+255);right=0;geometry=0
            do fi=1,fl-fs+1
               ff=fs+fi-1;i=faces(1,ff);r=faces(2,ff);f=faces(3,ff)
               a=(f+1)/2;signface=1
               if(mod(f,2)==1)signface=-1
               left(:,1:nq,fi)=donor(:,1:nq,i)
               geometry(:,fi)=[real(a,dp),signface,mesh%width(i),0d0,cdt*mesh%dx**2]
               if(r>0)then
                  right(:,1:nq,fi)=donor(:,1:nq,r);geometry(4,fi)=mesh%width(r)
               endif
            enddo
            call mn_dispatch_flux(b%harmonic(:,first:first+nq-1),b%weight(first:first+nq-1), &
                 b%direction(:,first:first+nq-1),left(:,1:nq,1:fl-fs+1),right(:,1:nq,1:fl-fs+1), &
                 geometry(:,1:fl-fs+1),face_flux(:,1:fl-fs+1),status)
            if(status/=0)then
               face_trace: do fi=1,fl-fs+1
                  do k=1,nq
                     do component=1,4
                        if(ieee_is_finite(left(component,k,fi)).and. &
                             ieee_is_finite(right(component,k,fi)))cycle
                        ff=fs+fi-1;i=faces(1,ff);r=faces(2,ff);f=faces(3,ff);a=(f+1)/2
                        bad_component=component;bad_q=first+k-1
                        bad_right_cell=0
                        if(r>=1.and.r<=mesh%nall)bad_right_cell=mesh%cells(r)
                        write(*,*)'M_N_BAD_DONOR_FACE rank/level/face/cells/slots/kind/owner=', &
                             myid,mesh%level,ff,i,r,mesh%cells(i),bad_right_cell, &
                             mesh%kind(f,i),mesh%owner(f,i)
                        write(*,*)'M_N_BAD_DONOR_COMPONENT q/axis/component=',bad_q,a,bad_component
                        write(*,*)'M_N_BAD_DONOR_LEFT=',donor(:,k,i)
                        if(r>=1.and.r<=mesh%nall)then
                           write(*,*)'M_N_BAD_DONOR_RIGHT=',donor(:,k,r)
                           write(*,*)'M_N_BAD_DONOR_RIGHT_CACHE M0/top/norm=', &
                                extended(1,r),cache(b%nm,r),cache(b%nm+1,r)
                        else
                           write(*,*)'M_N_BAD_DONOR_RIGHT=physical-boundary'
                        endif
                        if(r>=1.and.r<=mesh%nleaf)then
                           do opposite=1,3
                              neighbor_left=mesh%neighbor(2*opposite-1,r)
                              neighbor_right=mesh%neighbor(2*opposite,r)
                              write(*,*)'M_N_BAD_DONOR_STENCIL axis/indices/center-left-right=', &
                                   opposite,neighbor_left,r,neighbor_right
                              if(neighbor_left>0.and.neighbor_left<=mesh%nall) &
                                   write(*,*)'M_N_BAD_DONOR_STENCIL_VALUES left/center=', &
                                   donor(1,k,neighbor_left),donor(1,k,r)
                              if(neighbor_right>0.and.neighbor_right<=mesh%nall) &
                                   write(*,*)'M_N_BAD_DONOR_STENCIL_VALUES center/right=', &
                                   donor(1,k,r),donor(1,k,neighbor_right)
                           enddo
                        endif
                        exit face_trace
                     enddo
                  enddo
               enddo face_trace
               write(*,*)'M_N Euler face flux rejected level/angle/face/status=',mesh%level,first,fs,status
               exit
            endif
            do fi=1,fl-fs+1
               ff=fs+fi-1
               integrated_flux(:,ff)=integrated_flux(:,ff)+face_flux(:,fi)
            enddo
         enddo
         endif
         flux_error=max(flux_error,status)
      enddo
      status=flux_error
      call mn_collective_status(status)
      if(status/=0)then
         write(*,*)'M_N Euler collective flux rejected level/status=',mesh%level,status
         return
      endif
      deallocate(donor)
      if(allocated(left))deallocate(left,right,geometry,face_flux)
      do ff=1,nface
         if(faces(2,ff)==0)boundary=boundary+integrated_flux(:,ff)
      enddo
      ! Keep -x,+x,-y,+y,-z,+z channels separate through reverse SUM, then
      ! combine in that physical order at the receiving cell. A face is
      ! still computed once with equal/opposite conservative increments.
      ! Fine-to-coarse faces continue to SUM into their coarse face channel.
      ! Reuse the existing 128-column donor exchange workspace: no new
      ! mesh-capacity-sized work array and no persistent angular state.
      reverse_tile=min(field_tile,size(field,2)/6)
      do first=1,b%nm,reverse_tile
         last=min(b%nm,first+reverse_tile-1);ncol=last-first+1
!$omp parallel do schedule(static) private(ff,i,r,f,opposite,component,j)
         do col=1,ncol
            component=first+col-1
            field(:,6*(col-1)+1:6*col)=0d0
            do ff=1,nface
               i=faces(1,ff);r=faces(2,ff);f=faces(3,ff)
               opposite=f+1
               if(mod(f,2)==0)opposite=f-1
               j=6*(col-1)+f
               field(i,j)=field(i,j)-integrated_flux(component,ff)
               if(r>0)then
                  j=6*(col-1)+opposite
                  field(r,j)=field(r,j)+integrated_flux(component,ff)
               endif
            enddo
         enddo
!$omp end parallel do
         call exchange(field(:,1:6*ncol),.true.,status)
         if(status/=0)then
            write(*,*)'M_N Euler reverse halo rejected level/first/status=',mesh%level,first,status
            return
         endif
!$omp parallel do schedule(static) private(flux,f,col)
         do i=1,mesh%nowned
            flux(1:ncol)=0
            do f=1,6
               do col=1,ncol
                  flux(col)=flux(col)+field(i,6*(col-1)+f)
               enddo
            enddo
            output(first:last,i)=projected_base(first:last,i)+flux(1:ncol)/mesh%volume(i)
         enddo
!$omp end parallel do
      enddo
      status=0
      if(any(.not.ieee_is_finite(output)))status=mn_bad_step
      call mn_collective_status(status)
    end subroutine
  end subroutine

      subroutine sample_slopes_theta(b,mesh,extended,cache,replay,theta,samples)
        type(mn_basis),intent(in) :: b
        type(mn_amr_mesh),intent(in) :: mesh
        real(dp),intent(in) :: extended(:,:),cache(:,:)
        type(mn_angular_replay),intent(in) :: replay
        real(dp),intent(out) :: theta(:)
        real(dp),intent(inout) :: samples(:,:,:)
        integer :: first,nq,i,a,l,r,k
        real(dp) :: low,high,s
        theta=1
        ! Reuse the Euler angular tile as scratch. Each cell sees the same
        ! quadrature order, with synchronization at tile boundaries.
        do first=1,b%nq,size(samples,2)
           nq=min(size(samples,2),b%nq-first+1)
           call sample_angular_tile(b,mesh,extended,cache,replay,first,nq,samples)
!$omp parallel do schedule(static) private(i,k,a,l,r,low,high,s)
           do i=1,mesh%nleaf
              do k=1,nq
                 do a=1,3
                    l=mesh%neighbor(2*a-1,i);r=mesh%neighbor(2*a,i)
                    if(l==0.or.r==0)cycle
                    low=(samples(1,k,i)-samples(1,k,l))/(.5d0*(mesh%width(i)+mesh%width(l)))
                    high=(samples(1,k,r)-samples(1,k,i))/(.5d0*(mesh%width(i)+mesh%width(r)))
                    s=abs(mn_limited_slope(low,high,b%spatial_limiter))*mesh%dx
                    if(s>0)theta(i)=min(theta(i),samples(1,k,i)/s)
                 enddo
              enddo
           enddo
!$omp end parallel do
        enddo
      end subroutine

      subroutine sample_slopes_tile(b,mesh,extended,cache,replay,q_first,nq,theta,donor)
        type(mn_basis),intent(in) :: b
        type(mn_amr_mesh),intent(in) :: mesh
        real(dp),intent(in) :: extended(:,:),cache(:,:),theta(:)
        type(mn_angular_replay),intent(in) :: replay
        integer,intent(in) :: q_first,nq
        real(dp),intent(out) :: donor(:,:,:)
        integer :: i,a,l,r,k
        real(dp) :: low,high,slope(3)
        call sample_angular_tile(b,mesh,extended,cache,replay,q_first,nq,donor)
!$omp parallel do collapse(2) schedule(static) private(i,k,a,l,r,low,high,slope)
        do i=1,mesh%nall
           do k=1,nq
              slope=0
              if(i>mesh%nleaf)then
                 donor(2:4,k,i)=0d0
                 cycle
              endif
              do a=1,3
                 l=mesh%neighbor(2*a-1,i);r=mesh%neighbor(2*a,i)
                 if(l==0.or.r==0)cycle
                 low=(donor(1,k,i)-donor(1,k,l))/(.5d0*(mesh%width(i)+mesh%width(l)))
                 high=(donor(1,k,r)-donor(1,k,i))/(.5d0*(mesh%width(i)+mesh%width(r)))
                 slope(a)=mn_limited_slope(low,high,b%spatial_limiter)
              enddo
              donor(2:4,k,i)=theta(i)*slope
           enddo
        enddo
!$omp end parallel do
      end subroutine

      subroutine sample_angular_tile(b,mesh,extended,cache,replay,q_first,nq,samples)
        type(mn_basis),intent(in) :: b
        type(mn_amr_mesh),intent(in) :: mesh
        real(dp),intent(in) :: extended(:,:),cache(:,:)
        type(mn_angular_replay),intent(in) :: replay
        integer,intent(in) :: q_first,nq
        real(dp),intent(inout) :: samples(:,:,:)
        integer :: i,k,q,slot
!$omp parallel do collapse(2) schedule(static) private(i,k,q,slot)
        do i=1,mesh%nall
           do k=1,nq
              q=q_first+k-1
              ! Closure leaves the cached partition zero for unresolved
              ! all-subnormal vectors. Sample those vectors as vacuum.
              slot=replay%slot(i)
              if(slot>0)then
                 samples(1,k,i)=replay%angular(q,slot)
              else if(extended(1,i)>0.and.cache(b%nm+1,i)>0d0)then
                 samples(1,k,i)=extended(1,i)* &
                      exp(dot_product(cache(1:b%nm-1,i),b%harmonic(2:,q)- &
                      extended(2:,i)/extended(1,i))-cache(b%nm,i))/cache(b%nm+1,i)
              else
                 samples(1,k,i)=0
              endif
           enddo
        enddo
!$omp end parallel do
      end subroutine
end module
