! Frozen AMR fixture. The topology and registered native fields are inputs.
program composite_mpi_fixture
  use mpi_mod
  use amr_commons, only: dp
  use qumond_composite
  implicit none
  type(composite_mesh_t)::mesh
  type(composite_exchange_t)::exchange
  integer::rank,nrank,status,unit,slots,solve_case,i,nf,iterations,trial
  integer,allocatable::ids(:),owner(:),owner_index(:),face(:,:)
  real(dp),allocatable::gas(:,:),metrics(:,:),geom(:,:),gr(:,:),d(:),rhs(:),pn(:),pq(:),ph(:)
  real(dp)::params(5),resn,resq,mean_source,mean_rhs,elapsed,linear_seconds
  logical::fft_base,shared_pair,compare_pair
  character(300)::tag,path
  character(16)::mode
  call MPI_Init(status)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,status)
  call MPI_Comm_size(MPI_COMM_WORLD,nrank,status)
  call get_command_argument(1,tag)
  call get_command_argument(2,mode)
  shared_pair=trim(mode)=='shared-fft'
  compare_pair=shared_pair.or.trim(mode)=='separate-fft'
  fft_base=trim(mode)=='timed-fft'.or.compare_pair
  write(path,'(A,".",I0,".",I0)') trim(tag),nrank,rank
  open(newunit=unit,file=trim(path)//'.bin',form='unformatted',access='stream',status='old',action='read')
  read(unit)mesh%n,slots,nf,solve_case
  mesh%nface=nf;mesh%box=1d0
  allocate(ids(mesh%n),owner(slots-mesh%n),owner_index(slots-mesh%n),mesh%center(3,slots),mesh%width(slots), &
       mesh%volume(mesh%n),mesh%left(nf),mesh%right(nf),mesh%axis(nf),mesh%area(nf),mesh%distance(nf), &
       gas(4,mesh%n),face(3,nf),geom(2,nf),gr(3,mesh%n),d(mesh%n),rhs(mesh%n),pn(mesh%n),pq(mesh%n),ph(mesh%n))
  read(unit)params,ids,owner,owner_index,mesh%center,mesh%width,gas,face,geom
  close(unit)
  mesh%volume=mesh%width(:mesh%n)**3
  mesh%level=1-exponent(mesh%width)
  mesh%left=face(1,:);mesh%right=face(2,:);mesh%axis=face(3,:)
  mesh%area=geom(1,:);mesh%distance=geom(2,:)
  deallocate(face,geom)
  call composite_partition_geometry(mesh,status)
  call check("geometry",status)
  call composite_exchange_init(exchange,MPI_COMM_WORLD,mesh%n,owner,owner_index,status)
  call check("exchange setup",status)
  allocate(metrics(7+6*solve_case,mesh%n))
  linear_seconds=0d0
  if(trim(mode)=='timed-fft')then
     call apply_linear()
     call MPI_Barrier(MPI_COMM_WORLD,status)
     call check("timing barrier",status)
     linear_seconds=MPI_Wtime()
     do trial=1,32
        call apply_linear()
     enddo
     linear_seconds=(MPI_Wtime()-linear_seconds)/32
  endif
  elapsed=MPI_Wtime()
  if(nrank==1)then
     call composite_apply(mesh,gas(2,:),d,status)
  else
     call composite_apply(mesh,gas(2,:),d,status,exchange)
  endif
  call check("Newtonian Laplacian",status)
  metrics(1,:)=d
  if(nrank==1)then
     call composite_apply(mesh,gas(3,:),d,status)
  else
     call composite_apply(mesh,gas(3,:),d,status,exchange)
  endif
  call check("QUMOND Laplacian",status)
  metrics(2,:)=d
  if(nrank==1)then
     call composite_phantom(mesh,gas(2,:),params(2),params(1),params(3:5),ph,status)
  else
     call composite_phantom(mesh,gas(2,:),params(2),params(1),params(3:5),ph,status,exchange)
  endif
  call check("phantom density",status)
  metrics(3,:)=ph
  if(nrank==1)then
     call composite_slopes(mesh,gas(2,:),gr,status)
  else
     call composite_slopes(mesh,gas(2,:),gr,status,exchange)
  endif
  call check("Newtonian gradient",status)
  metrics(4,:)=gr(3,:)
  if(nrank==1)then
     call composite_slopes(mesh,gas(3,:),gr,status)
  else
     call composite_slopes(mesh,gas(3,:),gr,status,exchange)
  endif
  call check("QUMOND gradient",status)
  metrics(5:7,:)=gr
  resn=0d0;resq=0d0
  if(solve_case==1)then
     mean_source=composite_global_sum(exchange,sum(mesh%volume*gas(1,:)))
     rhs=params(1)*(gas(1,:)-mean_source)
     rhs=rhs-composite_global_sum(exchange,sum(mesh%volume*rhs))
     pn=0d0;pq=0d0
     if(shared_pair)then
        call solve_shared_pair()
     else
        call solve(pn,resn)
        if(nrank==1)then
           call composite_phantom(mesh,pn,params(2),params(1),params(3:5),ph,status)
        else
           call composite_phantom(mesh,pn,params(2),params(1),params(3:5),ph,status,exchange)
        endif
        call check("phantom from solved potential",status)
        rhs=rhs+params(1)*ph
        mean_rhs=composite_global_sum(exchange,sum(mesh%volume*rhs))
        if(abs(mean_rhs)>1d-12)call check("source integral",1)
        rhs=rhs-mean_rhs
        if(compare_pair)pq=pn
        call solve(pq,resq)
     endif
     if(nrank==1)then
        call composite_slopes(mesh,pq,gr,status)
     else
        call composite_slopes(mesh,pq,gr,status,exchange)
     endif
     call check("force from solved potential",status)
     metrics(8,:)=pn;metrics(9,:)=pq;metrics(10,:)=ph;metrics(11:13,:)=gr
  endif
  elapsed=MPI_Wtime()-elapsed
  open(newunit=unit,file=trim(path)//'.out',form='unformatted',access='stream',status='new',action='write')
  write(unit)mesh%n,ids,metrics
  close(unit)
  open(newunit=unit,file=trim(path)//'.metrics',status='new',action='write')
  write(unit,'(A,I0,A,I0,4(A,ES24.16E3),A)') &
       '{"leaves":',mesh%n,',"ghosts":',slots-mesh%n,',"residual_newton":',resn, &
       ',"residual_qumond":',resq,',"seconds":',elapsed,',"linear_seconds":',linear_seconds,'}'
  close(unit)
  call MPI_Finalize(status)
contains
  subroutine apply_linear()
    if(nrank==1)then
       call composite_apply(mesh,gas(2,:),d,status)
    else
       call composite_apply(mesh,gas(2,:),d,status,exchange)
    endif
    call check("linear timing",status)
  end subroutine

  subroutine check(context,code)
    character(*),intent(in)::context
    integer,intent(in)::code
    integer::ignored
    if(code==0)return
    write(*,*)trim(context),rank,code
    call MPI_Abort(MPI_COMM_WORLD,3,ignored)
    error stop "MPI_Abort returned"
  end subroutine

  subroutine solve(x,residual)
    real(dp),intent(inout)::x(:)
    real(dp),intent(out)::residual
    integer::maxiter,restart
    real(dp)::rtol
    maxiter=2000;restart=40;rtol=1d-10
    if(compare_pair)then
       maxiter=1200;rtol=1d-9
    else if(trim(tag)=="gas64")then
       maxiter=4000;restart=80
    endif
    if(nrank==1)then
       call composite_solve(mesh,rhs,x,rtol,maxiter,restart,iterations,residual,status,fft_base=fft_base)
    else
       call composite_solve(mesh,rhs,x,rtol,maxiter,restart,iterations,residual,status,fft_base=fft_base,exchange=exchange)
    endif
    call check("GMRES",status)
    if(rank==0)write(*,*)'True residual and iterations',residual,iterations
  end subroutine
  subroutine solve_shared_pair()
    integer::count(2)
    real(dp)::residual(2),balance,volume
    character(len=80)::failure
    volume=composite_global_sum(exchange,sum(mesh%volume))
    if(nrank==1)then
       call composite_solve_qumond(mesh,rhs,volume,pn,pq,.false.,ph,params(1),params(2),params(3:5), &
            count,residual,balance,failure,fft_base)
    else
       call composite_solve_qumond(mesh,rhs,volume,pn,pq,.false.,ph,params(1),params(2),params(3:5), &
            count,residual,balance,failure,fft_base,exchange)
    endif
    if(len_trim(failure)>0)call check(failure,1)
    resn=residual(1);resq=residual(2)
    if(rank==0)write(*,*)'True residual and iterations',resn,count(1)
    if(rank==0)write(*,*)'True residual and iterations',resq,count(2)
  end subroutine
end program
