! Coarse-step publication of unresolved CCSN shells. The usual fine feedback
! commits ejecta and retains any resolved heat. A request contains only the
! explosion energy removed from that same source transaction.
module stellar_ccsn_amr
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use amr_commons
  use hydro_commons, only: uold
#ifdef DUST_DYNAMICS
  use hydro_commons, only: dust_relative_motion, ndust_phase
  use dust_phase_state, only: dust_phase_read
#endif
  use stellar_ramses_bridge, only: balance_ccsn_radial_weights, stage_ccsn_shell_update, ramses_bridge_ok
#include "amr_index.h"
  implicit none
  private
  integer, parameter :: packet_width=7, samples_per_face=4, samples_per_shell=6*samples_per_face
  real(dp), allocatable, save :: pending(:,:)
  integer, save :: n_pending=0

  public :: queue_ccsn_shell, publish_ccsn_shells

contains

  subroutine queue_ccsn_shell(center,width,energy,scalar_impulse,thermal_energy,ierr)
    real(dp),intent(in) :: center(3),width,energy,scalar_impulse,thermal_energy
    integer,intent(out) :: ierr
    real(dp),allocatable :: grown(:,:)
    integer :: capacity

!$omp critical(ccsn_queue)
    capacity=0
    if(allocated(pending))capacity=size(pending,2)
    ierr=0
    if(n_pending==capacity)then
       allocate(grown(packet_width,max(64,2*capacity)),stat=ierr)
       if(ierr==0)then
          if(n_pending>0)grown(:,:n_pending)=pending(:,:n_pending)
          call move_alloc(grown,pending)
       endif
    endif
    if(ierr==0)then
       n_pending=n_pending+1
       pending(:,n_pending)=[center,width,energy,scalar_impulse,thermal_energy]
    endif
!$omp end critical(ccsn_queue)
  end subroutine queue_ccsn_shell

  subroutine publish_ccsn_shells(ierr)
    integer,intent(out) :: ierr
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    real(dp),allocatable :: packets(:,:),points(:,:),material(:,:),requests(:,:),updates(:,:)
    integer(i8b),allocatable :: keys(:),ordered_keys(:)
    integer,allocatable :: counts(:),displacements(:),hits(:),sample_order(:),sample_cell(:)
    integer,allocatable :: parent(:),first_shell(:),component(:),cell_order(:)
    integer,allocatable :: indices(:),levels(:)
    real(dp) :: x(nvector,3),sl,st,sd,sv,snh,st2,es,ps,dx,volume,axis_sign
    real(dp) :: ds(3), mass, momentum(3), radiated, center(3), origin(3), mesh_scale
    real(dp) :: rays(3,samples_per_shell), weighted_rays(3,samples_per_shell), angles(samples_per_shell)
    real(dp) :: torque(3), angular_residual, radius, requested_momentum
    real(dp) :: committed(4), momentum_residual, energy_residual, supplied
#ifdef DUST_DYNAMICS
    real(dp) :: phase_mass(ndust_phase),phase_momentum(3,ndust_phase),kinetic
#endif
    real(dp),allocatable :: dm(:,:),de(:),loss(:),group_mass(:),group_momentum(:,:),group_impulse(:,:)
    real(dp),allocatable :: group_energy(:),group_retention(:)
    integer :: ns,np,n_unique,first,last,j,k,r,s,f,a,b,c,q,h,i,owner,cell,lev,status,nh,grid,child
    integer :: mixed_stencils, interrank_stencils
#ifndef WITHOUTMPI
    integer :: info
#endif

    ierr=0
    allocate(counts(ncpu),displacements(ncpu))
#ifndef WITHOUTMPI
    call MPI_ALLGATHER(n_pending,1,MPI_INTEGER,counts,1,MPI_INTEGER,MPI_COMM_WORLD,info)
    if(info/=0)call MPI_ABORT(MPI_COMM_WORLD,info,status)
#else
    counts(1)=n_pending
#endif
    ns=sum(counts)
    if(ns==0)return
    displacements(1)=0
    do i=2,ncpu
       displacements(i)=displacements(i-1)+packet_width*counts(i-1)
    enddo
    allocate(packets(packet_width,ns))
    if(.not.allocated(pending))allocate(pending(packet_width,1))
#ifndef WITHOUTMPI
    call MPI_ALLGATHERV(pending,packet_width*n_pending,MPI_DOUBLE_PRECISION,packets, &
         packet_width*counts,displacements,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,info)
    if(info/=0)call MPI_ABORT(MPI_COMM_WORLD,info,status)
#else
    packets=pending(:,:ns)
#endif

    ! Sample four quadrants just across each face. A same-level or coarser
    ! neighbor receives all coincident samples. Fine neighbors receive their
    ! respective area shares. Each opposite face has exactly the same impulse.
    np=samples_per_shell*ns
    allocate(points(3,np),keys(np),material(8,np),hits(np),indices(nvector),levels(nvector))
    do s=1,ns
       dx=packets(4,s)
       do f=1,6
          a=(f+1)/2;b=mod(a,3)+1;c=mod(b,3)+1
          axis_sign=real(2*mod(f,2)-1,dp)
          do q=1,samples_per_face
             j=(s-1)*samples_per_shell+(f-1)*samples_per_face+q
             ds(a)=axis_sign*0.50001_dp*dx
             ds(b)=real(2*mod(q,2)-1,dp)*0.25_dp*dx
             ds(c)=real(2*((q-1)/2)-1,dp)*0.25_dp*dx
             points(:,j)=modulo(packets(1:3,s)+ds,boxlen)
          enddo
       enddo
    enddo
    keys=0; material=0; hits=0; status=0
    mesh_scale=boxlen/dble(icoarse_max-icoarse_min+1)
    origin=real([icoarse_min,jcoarse_min,kcoarse_min],dp)
    do first=1,np,nvector
       last=min(np,first+nvector-1)
       x(:last-first+1,:)=transpose(points(:,first:last))
       call get_cell_index(indices,levels,x,nlevelmax,last-first+1)
       do j=first,last
          k=j-first+1;cell=indices(k)
          if(cell<=ncoarse.or.cell>size(uold,1))cycle
          if(son(cell)/=0)cycle
          grid=IGRID_OF(cell)
          ! The parent cell owns this grid. A leaf's own map can name a
          ! different domain, including on a ghost after Hilbert migration.
          if(father(grid)<=0)cycle
          if(cpu_map(father(grid))/=myid)cycle
          lev=levels(k)
          if(lev<levelmin.or.lev>nlevelmax)cycle
          dx=mesh_scale*0.5d0**lev
          volume=dx**3
          child=ICHILD_OF(cell)-1
          do a=1,3
             center(a)=(xg(grid,a)-origin(a))*mesh_scale+merge(0.5_dp,-0.5_dp,btest(child,a-1))*dx
          enddo
          mass=uold(cell,1);momentum=uold(cell,2:4)
#ifdef DUST_DYNAMICS
          if(dust_relative_motion)then
             call dust_phase_read(uold(cell,:),phase_mass,phase_momentum,mass,momentum,kinetic,h)
             if(h/=0)status=1
          endif
#endif
          keys(j)=ior(ishft(int(myid,i8b),32),int(cell,i8b))
          material(:,j)=[mass*volume,momentum*volume,volume,center]
          hits(j)=1
       enddo
    enddo
    deallocate(points)
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(status,ierr,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(info/=0)call MPI_ABORT(MPI_COMM_WORLD,info,status)
    if(ierr/=0)return
    call MPI_ALLREDUCE(MPI_IN_PLACE,hits,np,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
    if(info/=0)call MPI_ABORT(MPI_COMM_WORLD,info,status)
#endif
    ierr=1
    if(any(hits/=1).or.status/=0)return
    deallocate(hits)
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(MPI_IN_PLACE,keys,np,MPI_INTEGER8,MPI_MAX,MPI_COMM_WORLD,info)
    if(info/=0)call MPI_ABORT(MPI_COMM_WORLD,info,status)
    call MPI_ALLREDUCE(MPI_IN_PLACE,material,8*np,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
    if(info/=0)call MPI_ABORT(MPI_COMM_WORLD,info,status)
#endif

    ! Canonicalize sample targets. Union shells that share a receiving cell
    ! so energy capping sees the sum of all kicks there. Disconnected shells
    ! are independent and do not throttle each other.
    allocate(ordered_keys(np),sample_order(np),sample_cell(np),parent(ns),first_shell(np))
    call sort_targets(keys,sample_order)
    ordered_keys=keys(sample_order)
    parent=[(s,s=1,ns)]
    n_unique=0
    do j=1,np
       k=sample_order(j)
       s=1+(k-1)/samples_per_shell
       if(j==1)then
          n_unique=1;first_shell(n_unique)=s
       else if(ordered_keys(j)/=ordered_keys(j-1))then
          n_unique=n_unique+1;first_shell(n_unique)=s
       else
          r=component_root(s)
          h=component_root(first_shell(n_unique))
          parent(max(r,h))=min(r,h)
       endif
       sample_cell(k)=n_unique
    enddo

    call units(sl,st,sd,sv,snh,st2)
    es=sd*sl**3*sv**2;ps=sd*sl**3*sv
    if(.not.all(ieee_is_finite([es,ps])).or.min(es,ps)<=0)return
    allocate(requests(5,n_unique),updates(4,n_unique),component(n_unique),cell_order(n_unique))
    requests=0;updates=0;angles=1
    angular_residual=0; mixed_stencils=0; interrank_stencils=0
    do s=1,ns
       first=(s-1)*samples_per_shell+1
       last=first+samples_per_shell-1
       do q=1,samples_per_shell
          rays(:,q)=modulo(material(6:8,first+q-1)-packets(:3,s)+0.5_dp*boxlen,boxlen)-0.5_dp*boxlen
       enddo
       call balance_ccsn_radial_weights(samples_per_shell,rays,angles,weighted_rays,status)
       if(status/=ramses_bridge_ok)then
          if(myid==1)write(*,*)'CCSN shell does not bracket its source, packet=',s,' center=',packets(:3,s)
          return
       endif
       if(any(material(5,first:last)/=material(5,first)))mixed_stencils=mixed_stencils+1
       if(any(ishft(keys(first:last),-32)/=ishft(keys(first),-32)))interrank_stencils=interrank_stencils+1
       radius=maxval(norm2(rays,dim=1))
       torque=[sum(rays(2,:)*weighted_rays(3,:)-rays(3,:)*weighted_rays(2,:)), &
               sum(rays(3,:)*weighted_rays(1,:)-rays(1,:)*weighted_rays(3,:)), &
               sum(rays(1,:)*weighted_rays(2,:)-rays(2,:)*weighted_rays(1,:))]
       angular_residual=max(angular_residual,maxval(abs(torque))/radius)
       requested_momentum=packets(6,s)/ps
       do q=1,samples_per_shell
          k=sample_cell(first+q-1)
          requests(:3,k)=requests(:3,k)+requested_momentum*weighted_rays(:,q)
          requests(4,k)=requests(4,k)+packets(5,s)/es/samples_per_shell
          requests(5,k)=requests(5,k)+packets(7,s)/es/samples_per_shell
       enddo
    enddo
    k=0
    do j=1,np
       if(j>1)then
          if(ordered_keys(j)==ordered_keys(j-1))cycle
       endif
       k=k+1
       keys(k)=ordered_keys(j)
       ! The destination cannot replace material still needed by a later
       ! sample, so keep the original sample index through the component sort.
       sample_cell(k)=sample_order(j)
       component(k)=component_root(first_shell(k))
       cell_order(k)=k
    enddo
    block
       ! Component indices are 32-bit integers, exactly representable in dp.
       real(dp) :: component_keys(n_unique)
       component_keys=real(component,dp)
       call quick_sort_dp(component_keys,cell_order,n_unique)
       component=int(component_keys)
    end block

    first=1;radiated=0
    do while(first<=n_unique)
       last=first
       do while(last<n_unique)
          if(component(last+1)/=component(first))exit
          last=last+1
       enddo
       nh=last-first+1
       allocate(dm(3,nh),de(nh),loss(nh),group_mass(nh),group_momentum(3,nh), &
            group_impulse(3,nh),group_energy(nh),group_retention(nh))
       do j=1,nh
          k=cell_order(first+j-1)
          group_mass(j)=material(1,sample_cell(k))
          group_momentum(:,j)=material(2:4,sample_cell(k))
          group_impulse(:,j)=requests(:3,k)
          group_energy(j)=requests(4,k)
          group_retention(j)=min(requests(5,k)/requests(4,k),1.0_dp)
       enddo
       call stage_ccsn_shell_update(nh,group_mass,group_momentum,group_impulse,group_energy, &
            group_retention,dm,de,loss,status)
       if(status/=ramses_bridge_ok)return
       do j=1,nh
          k=cell_order(first+j-1)
          volume=material(5,sample_cell(k))
          updates(:,k)=[dm(:,j),de(j)]/volume
       enddo
       radiated=radiated+sum(loss)
       deallocate(dm,de,loss,group_mass,group_momentum,group_impulse,group_energy,group_retention)
       first=last+1
    enddo

    ierr=1
    committed=0
    do k=1,n_unique
       committed=committed+material(5,sample_cell(k))*updates(:,k)
    enddo
    supplied=sum(packets(5,:))/es
    momentum_residual=maxval(abs(committed(:3)))/(sum(packets(6,:))/ps)
    energy_residual=abs(committed(4)+radiated-supplied)/supplied
    if(.not.all(ieee_is_finite([momentum_residual,energy_residual])))return
    if(max(momentum_residual,energy_residual,angular_residual)>1d-10)return

    ! No cell is touched until every connected shell and every authoritative
    ! row has passed. A failing transaction aborts before another checkpoint.
    status=0
    do k=1,n_unique
       owner=int(ishft(keys(k),-32))
       if(owner/=myid)cycle
       cell=int(iand(keys(k),int(z'FFFFFFFF',i8b)))
       if(.not.all(ieee_is_finite(uold(cell,2:5)+updates(:,k))))status=1
    enddo
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(status,ierr,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(info/=0)call MPI_ABORT(MPI_COMM_WORLD,info,status)
#else
    ierr=status
#endif
    if(ierr/=0)return
    do k=1,n_unique
       owner=int(ishft(keys(k),-32))
       if(owner/=myid)cycle
       cell=int(iand(keys(k),int(z'FFFFFFFF',i8b)))
       uold(cell,2:5)=uold(cell,2:5)+updates(:,k)
    enddo
    do lev=nlevelmax,levelmin,-1
       if(lev<nlevelmax)call upload_fine(lev)
       do i=2,5
          call make_virtual_fine_dp(uold(1,i),lev)
       enddo
    enddo
    n_pending=0
    if(myid==1)write(*,'(4(A,I0),5(A,ES16.8))') &
         'CCSN_SHELL_COMMIT shells=',ns,' cells=',n_unique, &
         ' mixed_stencils=',mixed_stencils,' interrank_stencils=',interrank_stencils, &
         ' source_erg=',sum(packets(5,:)),' radiated_erg=',radiated*es, &
         ' momentum_residual=',momentum_residual,' energy_residual=',energy_residual, &
         ' angular_residual=',angular_residual

  contains

    integer function component_root(node) result(root)
      integer,intent(in) :: node
      integer :: current,next_node
      root=node
      do while(parent(root)/=root)
         root=parent(root)
      enddo
      current=node
      do while(parent(current)/=current)
         next_node=parent(current)
         parent(current)=root
         current=next_node
      enddo
    end function component_root

    subroutine sort_targets(target_keys,order)
      integer(i8b),intent(in) :: target_keys(:)
      integer,intent(out) :: order(:)
      integer :: rank,size_on_rank,j,left,right,bucket(ncpu),cursor(ncpu),by_rank(size(order))
      integer,allocatable :: local_order(:)
      real(dp),allocatable :: local_keys(:)

      ! The cuRamses sorter in VPATH is the dp variant. Separate the rank
      ! first, then sort local 32-bit cell indices without losing bits from
      ! the packed 64-bit distributed identity.
      bucket=0
      do j=1,size(target_keys)
         rank=int(ishft(target_keys(j),-32))
         bucket(rank)=bucket(rank)+1
      enddo
      cursor(1)=0
      do rank=2,ncpu
         cursor(rank)=cursor(rank-1)+bucket(rank-1)
      enddo
      do j=1,size(target_keys)
         rank=int(ishft(target_keys(j),-32))
         cursor(rank)=cursor(rank)+1
         by_rank(cursor(rank))=j
      enddo
      allocate(local_order(maxval(bucket)),local_keys(maxval(bucket)))
      do rank=1,ncpu
         size_on_rank=bucket(rank)
         if(size_on_rank==0)cycle
         right=cursor(rank);left=right-size_on_rank+1
         local_keys(:size_on_rank)=real(iand(target_keys(by_rank(left:right)),int(z'FFFFFFFF',i8b)),dp)
         call quick_sort_dp(local_keys(:size_on_rank),local_order(:size_on_rank),size_on_rank)
         order(left:right)=by_rank(left-1+local_order(:size_on_rank))
      enddo
    end subroutine sort_targets

  end subroutine publish_ccsn_shells

end module stellar_ccsn_amr
