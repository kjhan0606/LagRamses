! Exercise the production sub2_star_formation on fixed primitive gas states.
! No particle creation or hydrodynamic update takes place.
program g451_stellar_draws
  use mpi
  use iso_fortran_env, only: int8
  use amr_commons, only: dp, nstep, ncoarse, ngridmax, amr_block_size, nvector, active, xg, son, flag2, dtnew, &
       sf_virial, eps_star, f_w, T2_star, g_star, rar_birth_level, rar_birth_cut
  use hydro_commons, only: uold, nvar, gamma, smallr
  implicit none
  real(dp),parameter :: means(4)=[0.0001_dp,0.04_dp,12._dp,0.04_dp]
  integer,parameter :: lev=20, octs=64, samples=8192
  integer :: task,ntasks,ier,oct,ind,ic,grid,first,count_grids,j,t,trial,span,particles,unit,nlocal
  integer :: packed(octs,samples),combined(octs,samples),debits(2),total_debits(2)
  integer :: origin(3),base(3),stored(octs),naccepted
  real(dp) :: scale,factG,mstar,nism,vol_loc,dx_loc,scale_nh,scale_t2,scale_l,scale_d,scale_t,scale_v,d0
  real(dp) :: lost,accepted,mean_events
  common /star_formation_1/ scale,factG,mstar,nism,vol_loc,dx_loc,scale_nh,&
       scale_t2,scale_l,scale_d,scale_t,scale_v,d0
  character(256) :: filename
  call MPI_Init(ier)
  call MPI_Comm_rank(MPI_COMM_WORLD,task,ier)
  call MPI_Comm_size(MPI_COMM_WORLD,ntasks,ier)
  if((ntasks/=1.and.ntasks/=2).or.nvector/=32.or.(nvar/=18.and.nvar/=19)) error stop 'layout'
  call get_command_argument(1,filename)
  if(task==0)open(newunit=unit,file=trim(filename),form='unformatted',access='stream',status='new')
  nlocal=octs/ntasks
  amr_block_size=nvector
  ncoarse=1
  ngridmax=nlocal
  allocate(active(lev),xg(nlocal,3),son(1+8*nlocal),flag2(1+8*nlocal),uold(1+8*nlocal,nvar))
  active(lev)%ngrid=nlocal
  allocate(active(lev)%igrid(nlocal))
  dx_loc=0.5_dp**lev
  vol_loc=dx_loc**3
  origin=[524288,262144,131072]
  do grid=1,nlocal
     ! Two ranks traverse disjoint interleaved octs in reverse spatial order.
     oct=grid
     if(ntasks==2)oct=octs-2*(grid-1)-task
     stored(grid)=oct
     base=origin+2*[mod(oct-1,4),mod((oct-1)/4,4),(oct-1)/16]
     xg(grid,:)=(real(base,dp)+1)*dx_loc
     active(lev)%igrid(grid)=grid
  end do
  son=0
  sf_virial=.false.
  eps_star=0.01_dp
  f_w=0
  T2_star=0
  g_star=1.6_dp
  rar_birth_level=lev
  rar_birth_cut=0.5_dp
  gamma=5._dp/3
  smallr=1.e-10_dp
  scale=1
  factG=1
  scale_l=1
  scale_d=1
  scale_t=1
  scale_v=1
  scale_nh=2
  scale_t2=1
  nism=1
  d0=0.5_dp
  uold=0
  uold(:,1)=1
  uold(:,5)=1.e4_dp
  uold(:,nvar)=1
  do trial=1,4
     ! Trial 3 covers the native Gaussian approximation. Trial 4 has insufficient mass.
     mean_events=means(trial)
     mstar=merge(0.6_dp,0.4_dp,trial==4)*vol_loc
     dtnew(lev)=mean_events*(mstar/vol_loc)*real(0.5427,dp)/eps_star
     span=merge(samples,128,trial<=2)
     packed=0
     debits=0
     do t=1,span
        nstep=t
        flag2=-1
        do first=1,nlocal,nvector
           count_grids=min(nvector,nlocal-first+1)
           call sub2_star_formation(lev,first,count_grids,particles,lost,accepted)
           naccepted=nint(accepted/mstar)
           if(particles/=naccepted.or.lost<0.or.abs(accepted/mstar-naccepted)>1.e-9_dp) error stop 'mass cap'
           debits=debits+[naccepted,nint(lost/mstar)]
        end do
        do grid=1,nlocal
           do ind=1,8
              j=(grid-1)/amr_block_size
              ic=ncoarse+(8*j+ind-1)*amr_block_size+mod(grid-1,amr_block_size)+1
              if(flag2(ic)<0.or.flag2(ic)>1)error stop 'unwritten or uncapped birth flag'
              if(flag2(ic)>0)packed(stored(grid),t)=ibset(packed(stored(grid),t),ind-1)
           end do
        end do
     end do
     call MPI_Reduce(packed,combined,octs*span,MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,ier)
     call MPI_Reduce(debits,total_debits,2,MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,ier)
     if(task==0)then
        if(sum(popcnt(combined(:,:span)))/=total_debits(1))error stop 'particle count differs from flags'
        if(trial==4.and.(total_debits(1)/=0.or.total_debits(2)==0))error stop 'insufficient mass'
        write(unit) total_debits
        write(unit) int(combined(:,:span)-128,int8)
        write(*,'(A,5(1X,I0))') 'DRAW_TRIAL',trial,ntasks,nvar,total_debits
     end if
  end do
  if(task==0)close(unit)
  call MPI_Finalize(ier)
end program
