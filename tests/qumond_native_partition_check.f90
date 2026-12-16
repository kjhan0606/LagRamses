! Called after normal RAMSES initial-condition and hierarchy setup.
subroutine check_qumond_native_partition()
  use amr_commons, only: dp,myid,ncpu,levelmin,son
  use hydro_commons, only: uold
  use qumond_composite
  use qumond_native_partition
  use qumond_composite_clouds, only: distributed_cloud_map_t,native_cloud_source_mpi,native_cloud_force_mpi
  use mpi_mod
  implicit none
  type(composite_mesh_t)::mesh
  type(composite_exchange_t)::exchange
  real(dp),allocatable::potential(:),laplacian(:),phantom(:),gradient(:,:)
  real(dp)::cell_sum(7),global_sum(7),box,x,y,z
  integer::i,f,l,r,counts(5),total(5),ierr
  call build_qumond_native_partition(mesh,exchange,ierr)
  call check(ierr,"native topology")
  allocate(potential(mesh%n),laplacian(mesh%n),phantom(mesh%n),gradient(3,mesh%n))
  box=mesh%box
  do i=1,mesh%n
     x=2d0*acos(-1d0)*mesh%center(1,i)/box
     y=2d0*acos(-1d0)*mesh%center(2,i)/box
     z=2d0*acos(-1d0)*mesh%center(3,i)/box
     potential(i)=sin(x)*cos(y)+0.25d0*sin(2d0*z+x)
  enddo
  call composite_apply(mesh,potential,laplacian,ierr,exchange)
  call check(ierr,"Laplacian")
  call composite_slopes(mesh,potential,gradient,ierr,exchange)
  call check(ierr,"gradient")
  call composite_phantom(mesh,potential,1d0,1d0,[0d0,0.5d0,0d0],phantom,ierr,exchange)
  call check(ierr,"phantom density")
  counts=[mesh%n,mesh%nface,0,0,0]
  do f=1,mesh%nface
     l=mesh%left(f);r=mesh%right(f)
     if(l<=mesh%n.and.r<=mesh%n)cycle
     counts(3)=counts(3)+1
     if(mesh%level(l)/=mesh%level(r))counts(4)=counts(4)+1
     i=mesh%axis(f)
     if(abs(mesh%center(i,r)-mesh%center(i,l))>0.5d0*box)counts(5)=counts(5)+1
  enddo
  cell_sum=[sum(mesh%volume),sum(mesh%volume*uold(mesh%cell,1)), &
       sum(mesh%volume*laplacian**2),sum(mesh%volume*sum(gradient**2,dim=1)), &
       sum(mesh%volume*phantom**2),sum(mesh%volume*laplacian),sum(mesh%volume*phantom)]
  call MPI_Allreduce(counts,total,size(counts),MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
  call check(ierr,"counts")
  call MPI_Allreduce(cell_sum,global_sum,size(cell_sum),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
  call check(ierr,"integrals")
  if(myid==1)then
     write(*,'(A,7(1X,I0),7(1X,ES25.17E3))') 'RAR_QUMOND_NATIVE_PARTITION_V1', &
          ncpu,total(1),total(2)-total(3)/2,total(3)/2,total(4)/2,total(5)/2, &
          sum(mod(total(3:5),2)),global_sum
  endif
  call check_cloud_coupling()
contains
  subroutine check_cloud_coupling()
    integer,parameter :: nb=5
    ! Three bodies straddle refinement boundaries and rank boundaries.
    ! Two more wrap around opposite periodic faces independently.
    real(dp),parameter :: x0(3,nb)=reshape([ &
         0.4995d0,0.4997d0,0.4999d0, 0.2497d0,0.4995d0,0.3755d0, &
         0.3751d0,0.2504d0,0.4995d0, 0.9995d0,0.0005d0,0.3415d0, &
         0.0008d0,0.7255d0,0.9994d0],[3,nb])
    real(dp),parameter :: mass(nb)=[1d0,0.4d0,0.1d0,0.7d0,0.2d0]
    type(distributed_cloud_map_t) :: clouds
    real(dp),allocatable :: position(:,:),local_mass(:),acceleration(:,:),force(:,:),density(:),reference(:)
    real(dp) :: expected(3,nb),expected_global(3,nb),candidate(3,nb),actual(3,nb), &
         cell_center(3),delta(3),width,half_cell,overlap,force_error,rho_error,largest,integral
    integer :: n,p,i,stat,c,owner(nb),owned(nb),on_this_rank(nb),counts(nb),crossed
    width=box*0.5d0**levelmin
    ! Ownership is deliberately unrelated to the cloud positions. On
    ! four ranks, at least two ranks own no bodies and must reply anyway.
    owner=1
    if(ncpu>1)owner(2::2)=2
    allocate(position(count(owner==myid),3),local_mass(count(owner==myid)), &
         acceleration(count(owner==myid),3))
    n=0
    do p=1,nb
       if(owner(p)/=myid)cycle
       n=n+1;owned(n)=p
       position(n,:)=x0(:,p)*box;local_mass(n)=mass(p)
    enddo
    allocate(force(size(son),3),density(mesh%n),reference(mesh%n))
    force=0d0;density=0d0
    do i=1,mesh%n
       force(mesh%cell(i),:)=gradient(:,i)
    enddo
    call native_cloud_source_mpi(mesh,position,width,local_mass,density,clouds)
    call native_cloud_force_mpi(mesh,clouds,force,acceleration)
    candidate=0d0
    do i=1,n
       candidate(:,owned(i))=acceleration(i,:)
    enddo
    call MPI_Allreduce(candidate,actual,3*nb,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,stat)
    call check(stat,'routed cloud force')
    ! Independent direct integration over the same owned leaves, with
    ! the shortest periodic distance along each axis.
    reference=0d0;expected=0d0;on_this_rank=0
    do i=1,mesh%n
       c=mesh%cell(i);cell_center=mesh%center(:,i);half_cell=mesh%width(i)*0.5d0
       do p=1,nb
          delta=abs(cell_center-box*x0(:,p))
          delta=min(delta,box-delta)
          overlap=product(max(0d0,min(2d0*half_cell,half_cell+0.5d0*width-delta)))/width**3
          if(overlap<=0d0)cycle
          reference(i)=reference(i)+mass(p)*overlap/mesh%volume(i)
          expected(:,p)=expected(:,p)+overlap*force(c,:)
          on_this_rank(p)=1
       enddo
    enddo
    call MPI_Allreduce(expected,expected_global,3*nb,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,stat)
    call check(stat,'direct cloud force')
    call MPI_Allreduce(on_this_rank,counts,nb,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,stat)
    call check(stat,'cloud recipients')
    crossed=count(counts>1)
    force_error=maxval(abs(expected_global-actual))/maxval(abs(expected_global))
    largest=composite_global_extreme(exchange,maxval(reference),minimum=.false.)
    rho_error=composite_global_extreme(exchange,maxval(abs(density-reference)),minimum=.false.)/largest
    integral=composite_global_sum(exchange,sum(density*mesh%volume))
    if((ncpu>1.and.crossed==0).or.force_error>1d-12.or.rho_error>1d-12.or.abs(integral-sum(mass))>1d-12) &
         call check(1,'distributed cloud assignment differs from direct integration')
    if(myid==1)write(*,'(A,2(1X,I0),3(1X,ES25.17E3))') 'RAR_QUMOND_NATIVE_CLOUD_MPI_V1', &
         ncpu,crossed,integral,rho_error,force_error
  end subroutine check_cloud_coupling

  subroutine check(status,operation)
    integer,intent(in)::status
    character(*),intent(in)::operation
    integer::ignored
    if(status==0)return
    write(*,*) 'QUMOND native partition failure',myid,operation,status
    call flush(6)
    call MPI_Abort(MPI_COMM_WORLD,3,ignored)
    error stop "MPI_Abort returned"
  end subroutine
end subroutine
