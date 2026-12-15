module g480_probe
  implicit none
  integer, allocatable :: tag_at_id(:), visits(:)
  real(8), allocatable :: signal(:,:)
  real(8) :: probe_a
  integer, parameter :: blocks=2930*64, channels=10
end module g480_probe

subroutine g480_probe_init(tags,total)
  use amr_commons
  use pm_commons
  use g480_probe
  implicit none
  include 'mpif.h'
  integer :: tags(*),p,ierr
  integer(i8b) :: total
  if(total>huge(1).or.total<1)error stop 'bad particle count'
  allocate(tag_at_id(total),visits(2930*8**(nlevelmax-8)),signal(channels,blocks))
  tag_at_id=0
  visits=0
  signal=0d0
  probe_a=aexp
  do p=1,npart
     if(idp(p)<1.or.idp(p)>total)error stop 'bad trace identity'
     tag_at_id(idp(p))=tags(p)
  enddo
  call MPI_ALLREDUCE(MPI_IN_PLACE,tag_at_id,size(tag_at_id),MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
  if(count(tag_at_id>0)/=size(visits))error stop 'incomplete labels'
end subroutine g480_probe_init

subroutine g480_collect(n,parts,forces,full,lev)
  use amr_commons
  use pm_commons
  use g480_probe
  use omp_lib, only: omp_get_num_threads
  implicit none
  integer :: n,parts(nvector),lev
  real(dp) :: forces(nvector,3)
  logical :: full(nvector)
  integer :: j,p,k,w,parent,sub,x,y,z,b
  if(.not.allocated(tag_at_id))return
  if(omp_get_num_threads()/=1)error stop 'single thread diagnostic'
  if(aexp/=probe_a)error stop 'unsynchronised initial forces'
  w=2**(nlevelmax-8)
  do j=1,n
     p=parts(j)
     if(idp(p)<1.or.idp(p)>size(tag_at_id))error stop 'invalid ID in force probe'
     k=tag_at_id(idp(p))
     if(k==0)cycle
     if(mp(p)/=0.5d0**(3*nlevelmax))error stop 'unexpected mass in force probe'
     visits(k)=visits(k)+1
     parent=(k-1)/w**3
     sub=mod(k-1,w**3)
     x=mod(sub,w)/(w/4)
     y=mod(sub/w,w)/(w/4)
     z=(sub/(w*w))/(w/4)
     b=1+x+4*y+16*z+64*parent
     signal(1,b)=signal(1,b)+1
     if(.not.full(j))signal(2,b)=signal(2,b)+1
     if(lev<nlevelmax)signal(3,b)=signal(3,b)+1
     signal(4:6,b)=signal(4:6,b)+forces(j,:)
     signal(7,b)=signal(7,b)+sum(forces(j,:)**2)
     signal(8:10,b)=signal(8:10,b)+vp(p,1:3)
  enddo
end subroutine g480_collect

subroutine g480_flush
  use amr_commons
  use g480_probe
  implicit none
  include 'mpif.h'
  integer :: ierr,u
  if(.not.allocated(tag_at_id))return
  call MPI_ALLREDUCE(MPI_IN_PLACE,visits,size(visits),MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
  if(any(visits/=1))then
     if(myid==1)write(*,*)'G480_BAD_VISITS',count(visits==0),count(visits>1)
     error stop 'synchronization coverage'
  endif
  call MPI_ALLREDUCE(MPI_IN_PLACE,signal,size(signal),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
  if(any(signal(1,:)/=8**(nlevelmax-10)))error stop 'incomplete L10 blocks'
  if(myid==1)then
     open(newunit=u,file='forces.bin',status='new',access='stream',form='unformatted')
     write(u)probe_a,signal
     close(u)
     write(*,*)'G480_INITIAL_FORCE',probe_a,size(visits)
  endif
  deallocate(tag_at_id,visits,signal)
end subroutine g480_flush
