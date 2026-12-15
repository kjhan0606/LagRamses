! Diagnostic-only Group 434 CPU startup. Tag the original L12 cell
! before displacements, then bind the tag to the ordinary RAMSES ID.
module rar_trace_store
  implicit none
  integer, parameter :: rar_total=75559226, rar_children=8994816
  integer(1), allocatable :: rar_tags(:)
  logical, allocatable :: rar_cells(:,:,:)
  integer, allocatable :: rar_bits(:)
  integer(8) :: rar_stats(4)=0
  integer :: rar_serial(2)=0
contains
  subroutine rar_begin(capacity)
    use omp_lib, only: omp_get_max_threads
    integer, intent(in) :: capacity
    integer :: unit,i,ix(3),ios
    real(8) :: point(3)
    if(omp_get_max_threads()/=1) error stop 'RAR trace requires one thread'
    allocate(rar_tags(capacity),rar_cells(0:255,0:255,0:255))
    rar_tags=0
    rar_cells=.false.
    open(newunit=unit,file='trace_points.txt',status='old',action='read')
    do i=1,2196
       read(unit,*) point
       ix=modulo(floor(point*256)+[-50,119,10],256)
       if(rar_cells(ix(1),ix(2),ix(3))) error stop 'Duplicate trace parent'
       rar_cells(ix(1),ix(2),ix(3))=.true.
    enddo
    read(unit,*,iostat=ios) point
    if(ios>=0) error stop 'Unexpected trace row'
    close(unit)
  end subroutine

  subroutine rar_bind()
    use pm_commons, only: npart,idp
    use amr_commons, only: myid
    implicit none
    include 'mpif.h'
    integer :: p,i,info
    allocate(rar_bits((rar_total+31)/32))
    rar_bits=0
    do p=1,npart
       if(idp(p)<1.or.idp(p)>rar_total) error stop 'Invalid initial ID'
       if(rar_tags(p)==0)cycle
       if(rar_tags(p)/=1)error stop 'Unexpected trace tag'
       i=int(idp(p))-1
       rar_bits(i/32+1)=ibset(rar_bits(i/32+1),mod(i,32))
    enddo
    deallocate(rar_cells,rar_tags)
    call MPI_ALLREDUCE(MPI_IN_PLACE,rar_bits,size(rar_bits),MPI_INTEGER,MPI_BOR,MPI_COMM_WORLD,info)
    if(info/=MPI_SUCCESS.or.sum(popcnt(rar_bits))/=rar_children) error stop 'Incomplete traced ID set'
    if(myid==1)write(*,'(A,1X,I0)')'RAR_TRACE_IDS_V1',sum(popcnt(rar_bits))
  end subroutine
end module

subroutine rar_count_cic(n,indices,full)
  use rar_trace_store
  use pm_commons, only: idp
  implicit none
  integer :: n,indices(*),i,j
  logical :: full(*)
  rar_stats(1)=rar_stats(1)+n
  do j=1,n
     if(idp(indices(j))<1.or.idp(indices(j))>rar_total)error stop 'Invalid CIC particle ID'
     i=int(idp(indices(j)))-1
     if(.not.full(j))rar_stats(2)=rar_stats(2)+1
     if(.not.btest(rar_bits(i/32+1),mod(i,32)))cycle
     rar_stats(3)=rar_stats(3)+1
     if(.not.full(j))rar_stats(4)=rar_stats(4)+1
  enddo
end subroutine

subroutine rar_emit_cic(stage,lev)
  use rar_trace_store
  use amr_commons, only: myid
  implicit none
  integer :: stage,lev
  rar_serial(stage)=rar_serial(stage)+1
  write(*,'(A,8(1X,I0))')'RAR_TRACE_CIC_V1',stage,rar_serial(stage),lev,myid,rar_stats
  rar_stats=0
end subroutine
