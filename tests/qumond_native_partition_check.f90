! Called after normal RAMSES initial-condition and hierarchy setup.
subroutine check_qumond_native_partition()
  use amr_commons, only: dp,myid,ncpu
  use hydro_commons, only: uold
  use qumond_composite
  use qumond_native_partition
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
contains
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
