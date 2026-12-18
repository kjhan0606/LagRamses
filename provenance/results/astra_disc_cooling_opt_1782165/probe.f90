program replay
  use cooling_module,only: solve_cooling,table,X,cooling_varmax
  use, intrinsic :: ieee_arithmetic,only:ieee_is_finite
  use ieee_arithmetic, only: ieee_value,ieee_quiet_nan
  use amr_parameters,only: cooling_extended_iterations
  use mpi
  implicit none
  integer::rank,ierr
  logical::failed
  integer :: nn,nt,k,n
  character(len=32) :: arg
  real(8) :: den(1),temp(1),metallicity(1),boost(1),delta(1),dt,chunk
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  cooling_extended_iterations=.true.
  call get_command_argument(1,arg)
  read(arg,*) n
  if(n<1)error stop 1
  open(91,file='on/cell.bin',status='old',form='unformatted',access='stream',action='read')
  read(91)nn,nt,X,cooling_varmax,den,temp,metallicity,boost,dt
  if(nn/=161.or.nt/=101.or.cooling_varmax/=256d0)error stop 2
  table%n1=nn;table%n2=nt
  allocate(table%nH(nn),table%T2(nt),table%cool(nn,nt),table%heat(nn,nt),table%cool_com(nn,nt), &
       table%heat_com(nn,nt),table%metal(nn,nt),table%cool_prime(nn,nt),table%heat_prime(nn,nt), &
       table%cool_com_prime(nn,nt),table%heat_com_prime(nn,nt),table%metal_prime(nn,nt))
  read(91)table%nH,table%T2,table%cool,table%heat,table%cool_com,table%heat_com,table%metal, &
       table%cool_prime,table%heat_prime,table%cool_com_prime,table%heat_com_prime,table%metal_prime
  close(91)
  call get_command_argument(2,arg)
  read(arg,*) cooling_varmax
  if(rank==0)cooling_varmax=256d0
  call get_command_argument(3,arg)
  if(rank==1)then
     select case(trim(arg))
     case('negative')
        temp=-1d0
     case('nan')
        temp=ieee_value(1d0,ieee_quiet_nan)
     case('stall')
        table%cool=100d0
        table%cool_prime=0d0
        cooling_varmax=1d300
     end select
  endif
  chunk=dt/dble(n)
  if(chunk*n/=dt)error stop 3
  do k=1,n
     call solve_cooling(den,temp,metallicity,boost,chunk,delta,1,failed)
     if(failed)call abort_native_cooling(rank+1,5)
     temp=temp+delta
     if(.not.ieee_is_finite(temp(1)).or.temp(1)<=0)error stop 4
  enddo
  call MPI_Barrier(MPI_COMM_WORLD,ierr)
  write(*,'(A,1X,I0,3(1X,ES26.17E3))')'FINISHED',n,dt,chunk,temp(1)
  call MPI_Finalize(ierr)
end program
