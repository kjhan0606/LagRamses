module amr_commons
  use amr_parameters
  use omp_lib

  logical::output_done=.false.                  ! Output just performed
  logical::init=.false.                         ! Set up or run
  logical::balance=.false.                      ! Load balance or run
  logical::shrink=.false.                       ! Shrink mesh or run
  logical::varcpu_restart_done=.false.          ! Force load_balance after variable-ncpu restart
  logical::varcpu_restart=.false.               ! Variable-ncpu restart in progress
  integer::ncpu_file=0                          ! ncpu from restart file (if varcpu_restart)
  integer::nstep=0                              ! Time step
  integer::nstep_coarse=0                       ! Coarse step
  integer::nstep_coarse_old=0                   ! Old coarse step
  integer::nflag,ncreate,nkill                  ! Refinements
  integer::ncoarse                              ! nx.ny.nz
  integer::ngrid_current                        ! Actual number of octs
  integer(i8b)::amr_mesh_epoch=0_i8b            ! Incremented whenever defrag renumbers grids

  real(dp)::emag_tot=0.0D0                      ! Total magnetic energy
  real(dp)::ekin_tot=0.0D0                      ! Total kinetic energy
  real(dp)::eint_tot=0.0D0                      ! Total internal energy
  real(dp)::epot_tot=0.0D0                      ! Total potential energy
  real(dp)::epot_tot_old=0.0D0                  ! Old potential energy
  real(dp)::epot_tot_int=0.0D0                  ! Time integrated potential
  real(dp)::const=0.0D0                         ! Energy conservation
  real(dp)::aexp_old=1.0D0                      ! Old expansion factor
  real(dp)::aexp_old2=0.0D0                      ! Old expansion factor at just before coarse time step
  real(dp)::aexp_old_fine=1.0D0                 ! Old expansion factor in fine steps
  real(dp)::aexp_step_limit=0.1D0               ! Maximum fractional aexp change per coarse step
  real(dp)::rho_tot=0.0D0                       ! Mean density in the box
  real(dp)::t=0.0D0                             ! Time variable

  ! executable identification
  CHARACTER(LEN=80)::builddate,patchdir
  CHARACTER(LEN=80)::gitrepo,gitbranch,githash

  ! Save namelist filename
  CHARACTER(LEN=80)::namelist_file

  ! MPI variables
  integer::ncpu,ndomain,myid,overload=1

  ! Friedman model variables
  integer::n_frw
  real(dp),allocatable,dimension(:)::aexp_frw,hexp_frw,tau_frw,t_frw

  ! Initial conditions parameters from grafic
  integer                  ::nlevelmax_part
  real(dp)                 ::aexp_ini=10.
  real(dp),dimension(1:MAXLEVEL)::dfact=1.0d0,astart
  real(dp),dimension(1:MAXLEVEL)::vfact
  real(dp),dimension(1:MAXLEVEL)::xoff1,xoff2,xoff3,dxini
  integer ,dimension(1:MAXLEVEL)::n1,n2,n3

  ! Level related arrays
  real(dp),dimension(1:MAXLEVEL)::dtold,dtnew ! Time step at each level
  real(dp),dimension(1:MAXLEVEL)::rho_max     ! Maximum density at each level
  integer ,dimension(1:MAXLEVEL)::nsubcycle=2 ! Subcycling at each level

  ! Pointers for each level linked list
  integer,allocatable,dimension(:,:)::headl
  integer,allocatable,dimension(:,:)::taill
  integer,allocatable,dimension(:,:)::numbl
  integer(i8b),allocatable,dimension(:,:)::numbtot

  ! Pointers for each level boundary linked list
  integer,allocatable,dimension(:,:)::headb
  integer,allocatable,dimension(:,:)::tailb
  integer,allocatable,dimension(:,:)::numbb

  ! Pointers for free memory grid linked list
  integer::headf,tailf,numbf,used_mem,used_mem_tot
  ! [RESIZABLE] Grow grid storage at runtime when the current capacity is
  ! exhausted.  This is the default; AMR_PARAMS can disable it explicitly.
  logical::ngridmax_auto=.true.

  ! Tree arrays
  real(dp),allocatable,dimension(:,:)::xg      ! grids position
  integer ,allocatable,dimension(:,:)::nbor    ! neighboring father cells
  integer ,allocatable,dimension(:)  ::father  ! father cell
  integer ,allocatable,dimension(:)  ::next    ! next grid in list
  integer ,allocatable,dimension(:)  ::prev    ! previous grid in list
  integer ,allocatable,dimension(:)  ::son     ! sons grids
  integer ,allocatable,dimension(:)  ::flag1   ! flag for refine
  integer ,allocatable,dimension(:)  ::flag2   ! flag for expansion

  ! Pre-computed neighbor grids for flag routines
  integer ,allocatable,dimension(:,:)::nbor_active_cache

  ! Variable-ncpu restart: per-level grid positions (for hydro/poisson Morton lookup)
  type varcpu_lvl_t
     real(dp), allocatable :: xg(:,:)   ! (ngrids, ndim) — grid positions from file
     integer :: ngrids = 0
  end type
  type(varcpu_lvl_t), allocatable :: varcpu_lvl(:)        ! (nlevelmax) per-level read data
  integer, allocatable :: varcpu_file_start(:,:)           ! (0:nfiles_local, nlevelmax) cumul grid count
  integer, allocatable :: varcpu_nactive(:,:)              ! (ncpu_file, nlevelmax) active grids per file
  integer, allocatable :: varcpu_my_files(:)               ! file indices assigned to this rank
  integer :: varcpu_nfiles_local = 0                       ! number of files this rank reads
  integer, allocatable :: varcpu_ngrid_file(:)             ! (1:nlevelmax) total grids per level in file
  integer, allocatable :: varcpu_grid_file_idx(:)          ! (1:ngridmax) local grid → file index (HDF5 path)

  ! Global indexing
  integer ,allocatable,dimension(:)  ::cpu_map  ! domain decomposition
  integer ,allocatable,dimension(:)  ::cpu_map2 ! new domain decomposition

  ! Hilbert key
  real(qdp),allocatable,dimension(:)::hilbert_key
  real(qdp),allocatable,dimension(:)::bound_key,bound_key2
  real(qdp)                         ::order_all_min,order_all_max

  ! Recursive bisection                                                                               
  real(dp),allocatable,dimension(:)    ::bisec_wall         ! bisection wall positions                
  integer ,allocatable,dimension(:,:)  ::bisec_next         ! next 2 child cells in bisection         
  integer::bisec_root                                       ! root of bisection tree                  

  integer,allocatable,dimension(:)     ::bisec_indx         ! map from leaf cell id to cpu id         
  real(dp),allocatable,dimension(:,:)  ::bisec_cpubox_min   ! cpu domains boxes                       
  real(dp),allocatable,dimension(:,:)  ::bisec_cpubox_max
  real(dp),allocatable,dimension(:,:)  ::bisec_cpubox_min2  ! cpu domains boxes for new decomp        
  real(dp),allocatable,dimension(:,:)  ::bisec_cpubox_max2

  integer(i8b),allocatable,dimension(:)::bisec_cpu_load     ! CPU loads (for stats)
  integer(i8b),allocatable,dimension(:,:)::bisec_hist       ! histograms for load computation         
  integer,allocatable,dimension(:)     ::bisec_hist_bounds  ! histogram splitting boundaries          
  integer,allocatable,dimension(:)     ::new_hist_bounds
  integer,allocatable,dimension(:)     ::bisec_ind_cell     ! histo swap id -> cell id map (big)
  integer,allocatable,dimension(:)     ::bisec_cell_level   ! store the level of leaf cells (compact)
  real(dp),allocatable,dimension(:)    ::bisec_cell_coord   ! cached cell coordinate (split direction)
  integer(i8b),allocatable,dimension(:)::bisec_cell_cost    ! cached cell cost (memory-weighted)
  integer :: bisec_ncells_loc = 0                            ! local cell count for histogram

  real(dp)::bisec_res                                       ! resolution parameters
  integer ::bisec_nres

  ! K-section decomposition (generalized recursive bisection)
  integer :: nksec_levels = 0                                ! total split levels
  integer, allocatable, dimension(:) :: ksec_factor          ! branching factor per level (1:nksec_levels)
  integer, allocatable, dimension(:) :: ksec_dir             ! split direction per level (1:nksec_levels)
  integer :: ksec_kmax = 2                                   ! max branching factor
  integer :: ksec_nbinodes = 0                               ! total tree nodes for ksection

  ! K-section tree arrays (generalized from bisection binary tree)
  real(dp), allocatable, dimension(:,:) :: ksec_wall         ! (ksec_nbinodes, 1:ksec_kmax-1) walls per node
  integer,  allocatable, dimension(:,:) :: ksec_next         ! (ksec_nbinodes, 1:ksec_kmax) children per node
  integer,  allocatable, dimension(:)   :: ksec_indx         ! leaf -> CPU id
  integer :: ksec_root = 0

  ! K-section tree navigation for hierarchical exchange
  integer, allocatable, dimension(:) :: ksec_cpumin     ! (1:ksec_nbinodes) min CPU id in subtree
  integer, allocatable, dimension(:) :: ksec_cpumax     ! (1:ksec_nbinodes) max CPU id in subtree
  integer, allocatable, dimension(:,:) :: ksec_cpu_path ! (1:ncpu, 1:nksec_levels) child index per level

  ! Communication structure
  type communicator
     integer                            ::ngrid
     integer                            ::npart
     integer     ,dimension(:)  ,pointer::igrid
     integer     ,dimension(:,:),pointer::f
     real(kind=8),dimension(:,:),pointer::u
     integer(i8b),dimension(:,:),pointer::fp
     real(kind=8),dimension(:,:),pointer::up
#ifdef ATON
     real(kind=8),dimension(:,:),pointer::u_radiation
#endif
  end type communicator

  ! Active grid, emission and reception communicators
  type(communicator),allocatable,dimension(:)  ::active
  type(communicator),allocatable,dimension(:,:)::boundary
  type(communicator),allocatable,dimension(:,:)::emission
  type(communicator),allocatable,dimension(:,:)::reception

  ! Types for physical boundary conditions
  CHARACTER(LEN=20)::type_hydro  ='hydro'
  CHARACTER(LEN=20)::type_accel  ='accel'
  CHARACTER(LEN=20)::type_flag   ='flag'

  ! Sparse rank x level work measurements and exponentially smoothed model.
  ! Raw samples are accumulated only every lb_timing_interval coarse steps.
  real(dp),dimension(1:MAXLEVEL) :: level_time_loc = 0d0
  integer(kind=8),dimension(1:MAXLEVEL) :: level_ncells_loc = 0_8
  real(dp),dimension(1:MAXLEVEL) :: level_cell_time_ema = 0d0
  real(dp),dimension(1:MAXLEVEL) :: level_mesh_scale_ema = 1d0
  ! A sample is a rank x level observation. Its EMA follows the AMR oct
  ! (one scalar per grid), including on ranks receiving someone else's grids.
  real(dp),allocatable :: lb_grid_ratio(:)
  real(dp),dimension(1:MAXLEVEL) :: lb_work_loc=0d0
  integer,bind(C,name='lb_clock_on'),volatile :: lb_clock_on=0
  real(kind=8),bind(C,name='lb_mpi_seconds'),volatile :: lb_mpi_seconds=0d0
  real(dp)::lb_step_time_ema=0d0
  real(dp)::lb_remap_time_ema=0d0
  real(dp)::lb_imbalance_ema=0d0
  logical::lb_imbalance_ema_valid=.false.
  integer::lb_last_remap_step=-1000000000

  ! Units specified by the user in the UNITS_PARAMS namelist for non-cosmo runs.
  ! These values shouldn't be used directly. Instead call units() in amr/units.f90.
  real(dp)::units_density=1.0  ! [g/cm^3]
  real(dp)::units_time=1.0     ! [seconds]
  real(dp)::units_length=1.0   ! [cm]

contains

  logical function lb_spatial_enabled()
    lb_spatial_enabled=.not.memory_balance.and.time_balance_alpha>0d0.and. &
         lb_timing_interval>0.and.(ordering=='hilbert'.or.ordering=='ksection')
  end function

  ! Only call at a serial safe point. New slots have the neutral prior.
  subroutine lb_reserve_grids(capacity)
    integer,intent(in)::capacity
    real(dp),allocatable::tmp(:)
    if(allocated(lb_grid_ratio))then
       if(size(lb_grid_ratio)>=capacity)return
    endif
    allocate(tmp(capacity))
    tmp=1d0
    if(allocated(lb_grid_ratio))tmp(1:size(lb_grid_ratio))=lb_grid_ratio
    call move_alloc(tmp,lb_grid_ratio)
  end subroutine

  subroutine lb_observe_grids(lev,ratio,alpha)
    integer,intent(in)::lev
    real(dp),intent(in)::ratio,alpha
    integer::g,j
    real(dp)::target
    ! Samples estimate a relative cost, not an absolute multiplier to
    ! compound at every update. Keep updates bounded even for tiny ranks.
    target=max(0.5d0,min(2d0,ratio))
    g=headl(myid,lev)
    do j=1,numbl(myid,lev)
       lb_grid_ratio(g)=lb_grid_ratio(g)+alpha*(target-lb_grid_ratio(g))
       g=next(g)
    enddo
  end subroutine

  ! The integer cut algorithms would erase small timing corrections if
  ! each leaf rounded independently. Carry the residual in child order
  ! within this oct only, independent of OpenMP scheduling and rank ID.
  integer(kind=8) function lb_leaf_cost(g,lev,npart,npair,niter,residual) result(cost)
    integer,intent(in)::g,lev,npart,npair
    integer(kind=8),intent(in)::niter
    real(dp),intent(inout)::residual
    real(dp)::factor,mesh,estimate
    cost=domain_leaf_cost(npart,npair,niter,level_mesh_scale_ema(lev))
    if(.not.allocated(lb_grid_ratio).or.memory_balance.or.time_balance_alpha<=0d0)return
    if(cost==huge(cost))return
    factor=1d0+min(time_balance_alpha,1d0)*(lb_grid_ratio(g)-1d0)
    ! Undo the integer mesh ceiling before blending the measured work.
    mesh=dble(max(0,work_weight_grid))*level_mesh_scale_ema(lev)/dble(twotondim)
    estimate=dble(cost)+(mesh-dble(ceiling(mesh,kind=8)))* &
         merge(dble(max(1_8,niter)),1d0,cost_weighting)
    estimate=max(1d0,estimate*factor)+residual
    if(estimate>=dble(huge(cost)))then
       cost=huge(cost)
    else
       cost=max(1_8,nint(estimate,kind=8))
       residual=estimate-dble(cost)
    endif
  end function

end module amr_commons
