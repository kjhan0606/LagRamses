module poisson_commons
  use amr_commons
  use poisson_parameters
  use qumond_composite

  ! Experimental fixed-hierarchy history path; the shared solver state remains
  ! authoritative unless explicitly enabled. This does not repair AMR source loss.
  logical :: qh_checked=.false.,qh_enabled=.false.,qh_publish=.false.,qh_evolve=.false.
  logical :: qh_mpi=.false.
  logical :: qh_pressure_rescue=.false.
  logical :: qh_stellar_sources=.false.,qh_sink_sources=.false.,qh_regrid=.false.
  logical :: qh_zoom_tracer=.false.
  integer, parameter :: qh_zoom_slot=18
  real(dp), parameter :: qh_zoom_scale=128d0
  logical :: qh_fresh_sink=.false.,qh_seed_window=.false.
  logical :: qh_sequential_seed=.false.
  logical :: qh_sink_capture=.false.,qh_capture_window=.false.
  integer,parameter :: qh_capture_source_bit=128
  integer :: qh_seed_start=0
  logical :: qh_empty_pic=.false.,qh_stellar_pic=.false.
  logical :: qh_checkpoint_restored=.false.
  integer :: qh_checkpoint_step=-1,qh_checkpoint_previous=-1
  integer :: qh_checkpoint_sources=0,qh_checkpoint_generation=0
  ! Cubical top-hat side lengths in fixed comoving code coordinates.
  ! Slot 1 is the particle cloud, slot 2 the physical sink cloud (zero if disabled).
  logical :: qh_cloud_ready=.false.,qh_cloud_recorded=.false.
  real(dp) :: qh_cloud_width(2)=0d0,qh_cloud_saved(2)=0d0
  real(dp) :: qh_checkpoint_proper_time=0d0
  integer :: qh_kick_unit=0
  integer :: qh_stage=0
  type(composite_mesh_t) :: qh_composite_mesh
  real(dp),allocatable :: qh_current(:,:),qh_previous(:,:),qh_rho_newton(:)
  real(dp),allocatable :: qh_time(:,:),qh_old_time(:,:)
  integer,allocatable :: qh_epoch(:,:)
  logical,allocatable :: qh_valid(:,:)
  integer,allocatable :: qh_cell_level(:),qh_grid_level(:),qh_son(:)
  real(dp),allocatable :: qh_xg(:,:)

  real(dp),allocatable,dimension(:)  ::phi,phi_old       ! Potential
  real(dp),allocatable,dimension(:)  ::rho               ! Density
  real(dp),allocatable,dimension(:)  ::rho_star          ! Star density
  real(dp),allocatable,dimension(:,:)::f                 ! 3-force

  ! Uniform-grid BIMOND fields. Retain the twin force until both particle
  ! half-kicks have consumed the previous gravity epoch.
  real(dp),allocatable :: bimond_rho_twin(:),bimond_rho_ordinary(:)
  real(dp),allocatable :: bimond_rho_phantom(:),bimond_phi_difference(:)
  real(dp),allocatable :: bimond_f_difference(:,:),bimond_f_twin(:,:)
  logical :: bimond_fields_ready=.false.
  real(dp) :: bimond_acceleration_max=0d0

  real(dp),allocatable,dimension(:)  ::rho_top   ! Density at last CIC level

  ! Multigrid lookup table for amr -> mg index mapping
  integer, allocatable, dimension(:) :: lookup_mg   ! Lookup table

  ! Communicator arrays for multigrid levels
  type(communicator), allocatable, dimension(:,:) :: active_mg
  type(communicator), allocatable, dimension(:,:) :: emission_mg

  ! Refined-MG exchange policy.  The communication graph is fixed during one
  ! solve, so auto selection is performed once per level and reused by every
  ! V-cycle.  Values are the EXCHANGE_* identifiers from dynamic_exchange.
  integer, allocatable, dimension(:) :: mg_forward_backend
  integer, allocatable, dimension(:) :: mg_reverse_backend
  real(dp), allocatable, dimension(:) :: mg_exchange_send_dp
  real(dp), allocatable, dimension(:) :: mg_exchange_recv_dp
  integer, allocatable, dimension(:) :: mg_exchange_send_int
  integer, allocatable, dimension(:) :: mg_exchange_recv_int

  ! Minimum MG level
  integer :: levelmin_mg

  ! Multigrid safety switch
  logical, allocatable, dimension(:) :: safe_mode

  ! A restart restores phi from the gravity dump.  Consume it once per level
  ! as the first Poisson initial guess; fresh runs retain the normal predictor.
  logical, allocatable, dimension(:) :: phi_restart_available

  ! A checkpoint may advertise its restored potential as a safe warm-start
  ! guess only when every active level has completed a Poisson solve since its
  ! most recent topology change.  Legacy checkpoints have no such marker.
  logical, allocatable, dimension(:) :: phi_checkpoint_level_valid

  ! Pre-computed neighbor grids for fine-level MG solver
  integer, allocatable, dimension(:,:) :: nbor_grid_fine

  ! Pre-computed neighbor grids/cpus for coarse-level MG solver
  type mg_nbor_cache_t
     integer, allocatable, dimension(:,:) :: grid  ! (0:2*ndim, 1:ngrid)
     integer, allocatable, dimension(:,:) :: cpu   ! (0:2*ndim, 1:ngrid)
  end type mg_nbor_cache_t
  type(mg_nbor_cache_t), allocatable, dimension(:) :: nbor_mg_cache

  ! GPU MG halo exchange arrays (emission/reception cell indices and buffers)
  integer, allocatable :: mg_halo_emit_cells(:)
  integer, allocatable :: mg_halo_recv_cells(:)
  real(dp), allocatable :: mg_halo_emit_buf(:)
  real(dp), allocatable :: mg_halo_recv_buf(:)
  integer :: mg_halo_n_emit = 0
  integer :: mg_halo_n_recv = 0

  ! GPU MG restrict/interp flat arrays
  integer, allocatable :: mg_ri_flat_offset(:)
  integer :: mg_ri_total_coarse = 0
  real(dp), allocatable :: mg_ri_coarse_rhs(:)
  real(dp), allocatable :: mg_ri_coarse_phi(:)

  ! Modified gravity scalar field (f_R or phi_nDGP)
  real(dp),allocatable,dimension(:)  ::scalar_gr       ! Scalar field
  real(dp),allocatable,dimension(:)  ::scalar_gr_old   ! Previous step (initial guess)

  ! Uniform Vainshtein-stencil topology.  nDGP/Galileon nonlinear
  ! corrections reuse an unchanged active-grid layout many times within
  ! one scalar solve, so build these Morton neighbours once per solve.
  integer,allocatable,dimension(:,:) ::vain_face_grid  ! (active grid, 6 faces)
  integer,allocatable,dimension(:,:) ::vain_xy_grid    ! (active grid, 4 xy edges)
  integer,allocatable,dimension(:,:) ::vain_xz_grid    ! (active grid, 4 xz edges)
  integer,allocatable,dimension(:,:) ::vain_yz_grid    ! (active grid, 4 yz edges)
  integer ::vain_cache_level=-1
  integer ::vain_cache_ngrid=-1
  logical ::vain_cache_ready=.false.

  ! Fuzzy Dark Matter (FDM) wavefunction
  real(dp),allocatable,dimension(:)  ::psi_re          ! Re(psi)
  real(dp),allocatable,dimension(:)  ::psi_im          ! Im(psi)

  ! Multipole coefficients
  real(dp),dimension(1:ndim+1)::multipole

contains

  ! init_time precedes both the GRAFIC header reads and particle creation.
  logical function qumond_pic_switch(name)
    character(len=*),intent(in)::name
    character(len=1)::flag
    integer::status
    call get_environment_variable(name,flag,status=status)
    qumond_pic_switch=.false.
    if(status==1.or.(status==0.and.flag=='0'))return
    if(status/=0.or.flag/='1')then
       write(*,*) trim(name),' requires 0 or 1'
       call clean_stop
    endif
    qumond_pic_switch=.true.
  end function qumond_pic_switch

  integer function qumond_checkpoint_source_mode() result(mode)
    mode=merge(1,0,qh_stellar_sources)+merge(2,0,qh_sink_sources)+ &
         merge(4,0,qh_fresh_sink)+merge(8,0,qh_regrid)+merge(16,0,qh_zoom_tracer)+ &
         merge(32,0,rar_composite_birth)+merge(64,0,qh_sequential_seed)+merge(qh_capture_source_bit,0,qh_sink_capture)
  end function qumond_checkpoint_source_mode

  subroutine qumond_prepare_empty_pic()
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use dust_mass_physics, only: dust_mass_enabled,dust_cooling
#ifdef PHASE0_STELLAR_ENRICHMENT
    use stellar_enrichment_config, only: user_source_model_requested,configured_radioactive_model
#endif
    character(len=32)::role
    integer::status
    qh_empty_pic=qumond_pic_switch('RAR_QUMOND_EMPTY_PIC')
    qh_stellar_pic=qumond_pic_switch('RAR_QUMOND_STELLAR_PIC')
    qh_fresh_sink=qumond_pic_switch('RAR_QUMOND_FRESH_SINK')
    if(qh_fresh_sink.and.(.not.qh_stellar_pic.or..not.sink))then
       write(*,*) 'Fresh composite sink requires stellar PIC and active sinks'
       call clean_stop
    endif
    if(rar_composite_birth.and..not.qh_stellar_pic)then
       write(*,*) 'Composite birth mask requires stellar PIC'
       call clean_stop
    endif
    if(.not.(qh_empty_pic.or.qh_stellar_pic))return
    if(qh_empty_pic.and.qh_stellar_pic)then
       write(*,*) 'Empty and stellar PIC modes are mutually exclusive'
       call clean_stop
    endif
    call qumond_history_configure()
    if(.not.qh_evolve.or.(qh_regrid.and..not.qh_stellar_pic).or..not.cosmo.or.filetype/='grafic'.or. &
         .not.hydro.or..not.pic.or..not.poisson.or.static.or.(ncpu>1.and..not.qh_stellar_pic).or.(nrestart/=0.and..not.qh_checkpoint_restored).or. &
         (star.neqv.qh_stellar_pic).or.(qh_stellar_sources.neqv.qh_stellar_pic).or. &
         (sink.neqv.qh_sink_sources).or.use_fdm.or.tracer.or.sidm.or.use_bimond.or.use_neutrino)then
       write(*,*) 'Composite cosmological PIC requires GRAFIC gas or a matching HDF5 checkpoint'
       call clean_stop
    endif
    call get_environment_variable('RAR_NATIVE_PARTICLE_ROLE',role,status=status)
    if(status/=1.and.(status/=0.or.trim(role)/='baryon'))then
       write(*,*) 'Empty PIC requires a baryon particle role'
       call clean_stop
    endif
    if(qh_stellar_pic)then
#ifdef PHASE0_STELLAR_ENRICHMENT
       if(.not.user_source_model_requested().or.configured_radioactive_model/='none'.or. &
            .not.metal.or..not.cooling.or.cooling_method/='original'.or. &
            dust_mass_enabled.or.dust_cooling/='none'.or.rt.or.radiation_transport/='none'.or. &
            sf_birth_properties.or..not.all(ieee_is_finite([m_star,n_star,eps_star])).or. &
            min(m_star,n_star,eps_star)<=0d0)then
          write(*,*) 'Stellar PIC requires SSP, metal and cooling physics with explicit positive birth parameters'
          call clean_stop
       endif
#else
       call clean_stop
#endif
    endif
  end subroutine qumond_prepare_empty_pic

  subroutine qumond_check_pic_header(baryon,matter)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real(sp),intent(in)::baryon,matter
    if(.not.(qh_empty_pic.or.qh_stellar_pic))return
    if(.not.all(ieee_is_finite([baryon,matter])).or..not.ieee_is_finite(omega_b).or. &
         baryon<=0._sp.or.baryon/=matter.or.baryon/=real(omega_b,sp))then
       write(*,*) 'Empty PIC requires matching positive GRAFIC Omega_b, Omega_m and namelist Omega_b'
       call clean_stop
    endif
  end subroutine qumond_check_pic_header

  subroutine qumond_history_configure()
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use hydro_parameters, only: nvar,nhydro,nener,ichem
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    character(len=8)::env
    integer::status,lev,rescue_local,rescue_min,rescue_max
#ifndef WITHOUTMPI
    integer::rescue_mpi_status
#endif
    logical::tracer_file
    if(qh_checked)return
    env=''
    call get_environment_variable('RAR_QUMOND_STAGE_HISTORY',env,status=status)
    qh_enabled=status==0.and.trim(env)=='1'
    env=''
    call get_environment_variable('RAR_QUMOND_COMPOSITE_PUBLISH',env,status=status)
    qh_publish=status==0.and.trim(env)=='1'
    env=''
    call get_environment_variable('RAR_QUMOND_COMPOSITE_EVOLVE',env,status=status)
    qh_evolve=status==0.and.trim(env)=='1'
    env=''
    call get_environment_variable('RAR_QUMOND_PRESSURE_RESCUE',env,status=status)
    rescue_local=-1
    if(status==1.or.(status==0.and.trim(env)=='0'))rescue_local=0
    if(status==0.and.trim(env)=='1')rescue_local=1
    rescue_min=rescue_local;rescue_max=rescue_local
#ifndef WITHOUTMPI
    if(ncpu>1)then
       call MPI_Allreduce(rescue_local,rescue_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,rescue_mpi_status)
       if(rescue_mpi_status/=MPI_SUCCESS)call qumond_history_abort()
       call MPI_Allreduce(rescue_local,rescue_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,rescue_mpi_status)
       if(rescue_mpi_status/=MPI_SUCCESS)call qumond_history_abort()
    endif
#endif
    if(rescue_min<0.or.rescue_min/=rescue_max)then
       write(*,*) 'QUMOND pressure rescue switch is invalid or differs across ranks'
       call qumond_history_abort()
    endif
    qh_pressure_rescue=rescue_min==1
    ! All ranks must enter the same number of collective tree passes.
    env=''
    call get_environment_variable('RAR_QUMOND_SEQUENTIAL_SEED',env,status=status)
    rescue_local=-1
    if(status==1.or.(status==0.and.trim(env)=='0'))rescue_local=0
    if(status==0.and.trim(env)=='1')rescue_local=1
    rescue_min=rescue_local;rescue_max=rescue_local
#ifndef WITHOUTMPI
    if(ncpu>1)then
       call MPI_Allreduce(rescue_local,rescue_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,rescue_mpi_status)
       if(rescue_mpi_status/=MPI_SUCCESS)call qumond_history_abort()
       call MPI_Allreduce(rescue_local,rescue_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,rescue_mpi_status)
       if(rescue_mpi_status/=MPI_SUCCESS)call qumond_history_abort()
    endif
#endif
    if(rescue_min<0.or.rescue_min/=rescue_max)then
       write(*,*) 'Invalid or inconsistent RAR_QUMOND_SEQUENTIAL_SEED'
       call qumond_history_abort()
    endif
    qh_sequential_seed=rescue_min==1
    if(qh_pressure_rescue.and..not.(qh_enabled.and.qh_publish.and.qh_evolve))then
       write(*,*) 'QUMOND pressure rescue requires history, publication and composite evolution'
       call qumond_history_abort()
    endif
    qh_mpi=ncpu>1.and.qh_evolve.and.qh_publish
    env=''
    call get_environment_variable('RAR_QUMOND_COMPOSITE_REGRID',env,status=status)
    qh_regrid=status==0.and.trim(env)=='1'
    if(qh_regrid.and.(.not.qh_evolve.or..not.poisson.or..not.hydro.or.static.or. &
         ((pic.or.star.or.sink).and..not.qh_stellar_pic).or.ic_refmap_fixed.or.ngridmax_auto))then
       write(*,*) 'QUMOND regrid requires gas or stellar GRAFIC and fixed grid capacity'
       call clean_stop
    endif
    env=''
    call get_environment_variable('RAR_QUMOND_STELLAR_SOURCES',env,status=status)
    qh_stellar_sources=status==0.and.trim(env)=='1'
    env=''
    call get_environment_variable('RAR_QUMOND_SINK_SOURCES',env,status=status)
    qh_sink_sources=status==0.and.trim(env)=='1'
    env=''
    call get_environment_variable('RAR_QUMOND_POST_FEEDBACK_CAPTURE',env,status=status)
    rescue_local=-1
    if(status==1.or.(status==0.and.trim(env)=='0'))rescue_local=0
    if(status==0.and.trim(env)=='1')rescue_local=1
    rescue_min=rescue_local;rescue_max=rescue_local
#ifndef WITHOUTMPI
    if(ncpu>1)then
       call MPI_Allreduce(rescue_local,rescue_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,rescue_mpi_status)
       if(rescue_mpi_status/=MPI_SUCCESS)call qumond_history_abort()
       call MPI_Allreduce(rescue_local,rescue_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,rescue_mpi_status)
       if(rescue_mpi_status/=MPI_SUCCESS)call qumond_history_abort()
    endif
#endif
    if(rescue_min<0.or.rescue_min/=rescue_max)then
       write(*,*) 'Invalid or inconsistent RAR_QUMOND_POST_FEEDBACK_CAPTURE'
       call qumond_history_abort()
    endif
    qh_sink_capture=rescue_min==1
    if(qh_sink_capture.and..not.(qh_evolve.and.qh_stellar_sources.and.qh_sink_sources.and.use_mond.and. &
         smbh.and.smbh_capture_ledger.and..not.spin_bh.and..not.qh_pressure_rescue.and. &
         (.not.qh_fresh_sink.or.qh_sequential_seed)))then
       write(*,*) 'QUMOND capture requires synchronized fixed-efficiency SMBHs with a capture ledger'
       call qumond_history_abort()
    endif
    qh_zoom_tracer=qumond_pic_switch('RAR_QUMOND_ZOOM_TRACER')
    if(qh_sequential_seed.and..not.(qh_evolve.and.qh_stellar_sources.and.qh_sink_sources.and. &
         qh_fresh_sink.and.rar_composite_birth.and.use_mond.and..not.qh_pressure_rescue))then
       write(*,*) 'Sequential seeding requires fresh dual-tracer QUMOND stellar and sink sources'
       call qumond_history_abort()
    endif
    if(rar_composite_birth.and..not.qh_zoom_tracer)then
       write(*,*) 'Composite birth mask requires the independent zoom level tracer'
       call clean_stop
    endif
    if(qh_zoom_tracer)then
       if(.not.qh_regrid.or..not.qh_stellar_pic.or.filetype/='grafic'.or. &
            nhydro/=5.or.nener/=0.or.nvar/=merge(19,qh_zoom_slot,rar_composite_birth).or.ichem+10>=qh_zoom_slot.or. &
            use_sgs.or.aton.or.nlevelmax>=int(qh_zoom_scale))then
          write(*,*) 'QUMOND zoom tracer requires native stellar regrid and reserved hydro slot 18'
          call clean_stop
       endif
       if(nrestart==0)then
          do lev=levelmin,nlevelmax
             if(initfile(lev)==' ')exit
             if(rar_composite_birth)then
                inquire(file=trim(initfile(lev))//'/ic_pvar_00014',exist=tracer_file)
                if(.not.tracer_file)then
                   write(*,*) 'Missing composite birth mask in ',trim(initfile(lev))
                   call clean_stop
                endif
             endif
             inquire(file=trim(initfile(lev))//'/ic_pvar_00013',exist=tracer_file)
             if(.not.tracer_file)then
                write(*,*) 'Missing QUMOND zoom tracer in ',trim(initfile(lev))
                call clean_stop
             endif
          enddo
       endif
    endif
    if(qh_regrid.and.qh_stellar_pic)then
       if(.not.qh_stellar_sources.or.(sink.neqv.qh_sink_sources).or.ivar_refine/=0.or. &
            rar_adaptive_birth.or.((rar_birth_level/=0).neqv.rar_composite_birth).or.sink_refine.or. &
            .not.all(ieee_is_finite(m_refine(levelmin:nlevelmax-1))).or. &
            any(m_refine(levelmin:nlevelmax-1)<=0d0))then
          write(*,*) 'Stellar composite regrid needs GRAFIC initialization and positive gas mass cuts'
          call clean_stop
       endif
    endif
    if(qh_sink_sources.and.(.not.qh_stellar_sources.or..not.sink))then
       write(*,*) 'Native sink sources require the synchronized stellar endpoint and sink physics'
       call clean_stop
    endif
    if(qh_stellar_sources.and.(.not.qh_evolve.or..not.star.or..not.pic.or.f_w/=0d0))then
       write(*,*) 'Native stellar sources require evolving PIC/stars and f_w=0'
       call clean_stop
    endif
#ifndef PHASE0_STELLAR_ENRICHMENT
    if(qh_stellar_sources)then
       write(*,*) 'Native stellar sources require the channel-resolved stellar build'
       call clean_stop
    endif
#endif
    if((qh_publish.and..not.qh_enabled).or.(qh_evolve.and..not.qh_publish))then
       write(*,*) 'QUMOND composite publication/evolution requires stage history and publication'
       call clean_stop
    endif
    qh_checked=.true.
  end subroutine qumond_history_configure

  subroutine qumond_record_kick(phase,cell,lev,source,receiver,halfdt,force,oldp,olde,newp,newe)
    integer,intent(in)::phase,cell,lev
    real(dp),intent(in)::source,receiver,halfdt,force(3),oldp(3),olde,newp(3),newe
    if(qh_kick_unit==0)return
!$omp critical(rar_gravity_kick_record)
    write(qh_kick_unit,'(3(I0,1X),14(ES24.16,1X))') phase,cell,lev,source,receiver,halfdt, &
         force,oldp,olde,newp,newe
!$omp end critical(rar_gravity_kick_record)
  end subroutine qumond_record_kick

  subroutine qumond_history_abort()
#ifndef WITHOUTMPI
    use mpi_mod
    integer::status
    if(ncpu>1)call MPI_Abort(MPI_COMM_WORLD,1,status)
#endif
    call clean_stop
  end subroutine

  subroutine qumond_history_enter(stage,ilevel)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use hydro_parameters, only: gamma,nener
#include "amr_index.h"
    integer,intent(in)::stage,ilevel
    character(len=8)::env
    integer::status,lev,g,grid,child,cell
    integer,allocatable::levels(:)
    logical::multilevel_publication,pressure_rescue
    call qumond_history_configure()
    if(.not.qh_enabled)return
    if(stage<1.or.stage>2)call clean_stop
    pressure_rescue=qh_pressure_rescue
    if(pressure_rescue)then
       ! This is a no-output uniform-grid diagnostic, not a restartable
       ! production mode. A checkpoint does not encode this switch.
       if(.not.qh_evolve.or..not.cosmo.or..not.pressure_fix.or.beta_fix/=0d0.or. &
            qh_regrid.or.qh_sink_sources.or.sink.or. &
            any(numbtot(1,levelmin+1:nlevelmax)>0).or.noutput/=1.or. &
            .not.ieee_is_finite(aout(1)).or.aout(1)<=1d0.or. &
            .not.ieee_is_finite(tout(1)).or.tout(1)<1d90.or.foutput<=nstepmax.or.fbackup<=nstepmax)then
          write(*,*) 'QUMOND pressure rescue requires uniform, zero-beta, no-sink, no-output diagnostics'
          call qumond_history_abort()
       endif
#ifdef DUST_DYNAMICS
       write(*,*) 'QUMOND pressure rescue does not support DUST_DYNAMICS builds'
       call qumond_history_abort()
#endif
    endif
#ifdef HYDRO_CUDA
    write(*,*) 'QUMOND stage history: GPU build unsupported'
    call clean_stop
#endif
    multilevel_publication=qh_publish.and.(static.or.(cosmo.and.qh_evolve))
    if((ncpu/=1.and..not.qh_mpi).or.(nrestart/=0.and..not.qh_checkpoint_restored).or.nremap/=0.or.(.not.static.and..not.qh_evolve).or. &
         (.not.use_mond.and..not.qh_publish).or.mond_type/=1.or.bimond_twin_matter.or. &
         nlevelmax<=levelmin.or.any(nsubcycle(levelmin:nlevelmax)/=1).or..not.use_fftw)then
       write(*,*) 'QUMOND stage history requires CPU FFTW and synchronized steps without load remap or subcycling'
       call qumond_history_abort()
    endif
    if(qh_mpi.and.(simple_boundary.or.((pic.or.star.or.sink).and..not.qh_stellar_pic)))then
       write(*,*) 'Distributed QUMOND requires periodic gas or cosmological stellar PIC'
       call qumond_history_abort()
    endif
    if(qh_mpi.and.qh_stellar_pic.and.(ordering/='hilbert'.or.use_cpubox_decomp))then
       write(*,*) 'Distributed QUMOND stellar PIC requires a Hilbert hierarchy'
       call qumond_history_abort()
    endif
    if(.not.multilevel_publication.and.(cosmo.or.nlevelmax/=levelmin+1))then
       write(*,*) 'QUMOND history needs composite publication for cosmology or additional AMR levels'
       call clean_stop
    endif
    if(cosmo)then
       ! GRAFIC stores Omega_m as binary32, while Omega_b comes from the namelist.
       if(.not.all(ieee_is_finite([aexp,h0,boxlen_ini,omega_b,omega_m])).or. &
            min(aexp,h0,boxlen_ini,omega_m,omega_b)<=0d0.or.boxlen/=1d0.or. &
            (abs(omega_b-omega_m)>1d-10*omega_m.and. &
             .not.(filetype=='grafic'.and.real(real(omega_b,sp),dp)==omega_m)).or. &
            gravity_type/=0.or.use_neutrino.or.omega_nu/=0d0.or.use_bimond.or.de_perturb.or. &
            use_coupled_de.or.use_quintessence.or.use_kessence.or.use_chaplygin.or.use_rvm.or. &
            use_horndeski.or.use_ede.or.w0/=-1d0.or.wa/=0d0)then
          write(*,*) 'Cosmological composite publication requires baryons only, a Lambda background and a unit code box'
          call clean_stop
       endif
       ! The original level-local thermal update runs at the shared endpoint
       ! after transport and before the second gravity kick. The restrictions
       ! below also apply to cosmological cooling.
       if(qh_evolve.and.((pic.neqv.(qh_empty_pic.or.qh_stellar_pic)).or.nener/=0.or.real(gamma,sp)/=real(5d0/3d0,sp)))then
          write(*,*) 'Cosmological evolution requires monatomic gas and an explicit mode for PIC'
          call clean_stop
       endif
    endif
    if(qh_evolve)then
       if(static.or.remap_thresh>0d0.or.lb_force_remap.or.use_sgs.or.(pressure_fix.and..not.pressure_rescue).or. &
            eeos_poly_coeff>0d0.or.simple_boundary.or.jeans_ncells>0d0.or.isothermal.or.delayed_cooling)then
          write(*,*) 'QUMOND evolving gas requires nonstatic gas, no remap/SGS/pressure fix/eEOS/boundary'
          call clean_stop
       endif
#ifdef SOLVERmhd
       write(*,*) 'QUMOND evolving gas does not support MHD'
       call clean_stop
#endif
       if(cooling.and.cooling_method/='original')then
          write(*,*) 'QUMOND evolving cooling requires original thermal operator'
          call clean_stop
       endif
#ifdef grackle
       if(cooling)then
          write(*,*) 'QUMOND evolving cooling does not support Grackle build'
          call clean_stop
       endif
#endif
    endif
    if(qh_publish)then
       if(.not.hydro.or.(pic.and..not.qh_evolve).or.(star.and..not.qh_stellar_sources).or. &
            (sink.and..not.qh_sink_sources).or.tracer.or.sidm.or. &
            (cooling.and..not.qh_evolve).or.neq_chem.or.rt.or.T2_star>0d0.or. &
            use_fR.or.use_nDGP.or.use_symmetron.or.use_dilaton.or.use_galileon.or.use_adm.or.use_fdm.or. &
            mond_mu_type/=1)then
          write(*,*) 'QUMOND composite publication excludes source creation, tracer/SIDM and extra gravity'
          call clean_stop
       endif
    endif
    allocate(levels(size(xg,1)));levels=0
    ! The native face lookup descends from the root, including covered ancestors below levelmin.
    do lev=1,nlevelmax
       do g=1,active(lev)%ngrid
          levels(active(lev)%igrid(g))=lev
       enddo
    enddo
    if(.not.allocated(qh_current))then
       allocate(qh_current(size(phi),2),qh_previous(size(phi),2),qh_rho_newton(size(phi)))
       allocate(qh_time(2,nlevelmax),qh_old_time(2,nlevelmax),qh_valid(2,nlevelmax),qh_epoch(2,nlevelmax))
       allocate(qh_cell_level(size(phi)),qh_grid_level(size(xg,1)),qh_son(size(son)),qh_xg(size(xg,1),ndim))
       qh_rho_newton=0d0
       qh_current=0d0;qh_previous=0d0;qh_time=0d0;qh_old_time=0d0;qh_valid=.false.
       qh_epoch=-1
       qh_grid_level=levels;qh_son=son;qh_xg=0d0;qh_cell_level=0
       do lev=1,nlevelmax
          do g=1,active(lev)%ngrid
             grid=active(lev)%igrid(g)
             qh_xg(grid,:)=xg(grid,:)
             do child=1,twotondim
                cell=ICELL_OF(grid,child)
                qh_cell_level(cell)=lev
             enddo
          enddo
       enddo
    else
       if(size(phi)/=size(qh_current,1).or.size(xg,1)/=size(qh_grid_level).or.size(son)/=size(qh_son))then
          write(*,*) 'QUMOND stage history: allocation changed; reconstruction not implemented'
          call qumond_history_abort()
       endif
       if(any(levels/=qh_grid_level))then
          write(*,*) 'QUMOND stage history: hierarchy changed; reconstruction not implemented'
          call qumond_history_abort()
       endif
       do grid=1,size(levels)
          if(levels(grid)==0)cycle
          if(any(xg(grid,:)/=qh_xg(grid,:)))then
             write(*,*) 'QUMOND stage history: grid relocation unsupported'
             call qumond_history_abort()
          endif
       enddo
       do cell=1,size(phi)
          if(cell>ncoarse.and.qh_cell_level(cell)==0)cycle
          if(son(cell)/=qh_son(cell))then
             write(*,*) 'QUMOND stage history: refinement changed; reconstruction not implemented'
             call qumond_history_abort()
          endif
       enddo
    endif
    deallocate(levels)
    qh_stage=stage
  end subroutine qumond_history_enter

  subroutine qumond_discard_cell_history()
    if(.not.allocated(qh_current))return
    deallocate(qh_current,qh_previous,qh_rho_newton,qh_time,qh_old_time,qh_valid,qh_epoch)
    deallocate(qh_cell_level,qh_grid_level,qh_son,qh_xg)
  end subroutine qumond_discard_cell_history

  subroutine qumond_history_capture(stage,ilevel)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    integer,intent(in)::stage,ilevel
    integer::cell
    logical::first
    real(dp)::gauge,amplitude
    if(.not.qh_enabled)return
    if(qh_stage/=stage)call clean_stop
    first=.not.qh_valid(stage,ilevel)
    if(.not.first)then
       if(t<qh_time(stage,ilevel))then
          write(*,*) 'QUMOND stage history: time reversal'
          call clean_stop
       endif
       if(t>qh_time(stage,ilevel))then
          where(qh_cell_level==ilevel)qh_previous(:,stage)=qh_current(:,stage)
          qh_old_time(stage,ilevel)=qh_time(stage,ilevel)
       endif
    endif
    do cell=1,size(phi)
       if(qh_cell_level(cell)/=ilevel)cycle
       if(.not.ieee_is_finite(phi(cell)))then
          write(*,*) 'QUMOND stage history: nonfinite solved potential'
          call clean_stop
       endif
       qh_current(cell,stage)=phi(cell)
       if(stage==1)qh_rho_newton(cell)=rho(cell)
       if(first)qh_previous(cell,stage)=phi(cell)
    enddo
    if(ilevel==levelmin)then
       gauge=sum(pack(qh_current(:,stage),qh_cell_level==ilevel))/ &
            real(count(qh_cell_level==ilevel),dp)
       amplitude=maxval(abs(pack(qh_current(:,stage),qh_cell_level==ilevel)))
       if(abs(gauge)>1d-10*max(amplitude,tiny(1d0)))then
          write(*,*) 'QUMOND stage history: base periodic gauge is not canonical',gauge,amplitude
          call clean_stop
       endif
    endif
    qh_epoch(stage,ilevel)=nstep_coarse
    if(first)qh_old_time(stage,ilevel)=t
    qh_time(stage,ilevel)=t;qh_valid(stage,ilevel)=.true.
    write(*,*) 'RAR_QUMOND_HISTORY_V1',stage,ilevel,t,qh_old_time(stage,ilevel),first
    if(stage==1.and.ilevel==nlevelmax)call qumond_composite_operator_check()
  end subroutine qumond_history_capture

  subroutine qumond_composite_operator_check()
    character(len=8)::env
    integer::status,ierr,d,f,l,r,ncheck,ninterface
    real(dp),allocatable::p(:),op(:),ph(:),gradient(:,:)
    real(dp)::vector(3),target(3),constant_error,affine_error,band,flux_balance,phantom_balance
    real(dp)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2,a0,external(3),fourpi
    env=''
    call get_environment_variable('RAR_QUMOND_COMPOSITE_OPERATOR',env,status=status)
    if(status/=0.or.trim(env)/='1')return
    if(qh_composite_mesh%n==0)then
       call composite_native_build(qh_composite_mesh,ierr)
       if(ierr/=0)then
          write(*,*) 'QUMOND composite operator: native topology failed',ierr
          call clean_stop
       endif
    endif
    associate(mesh=>qh_composite_mesh)
    allocate(p(mesh%n),op(mesh%n),ph(mesh%n),gradient(3,mesh%n))
    p=1d0;call composite_apply(mesh,p,op,ierr)
    if(ierr/=0)call clean_stop
    constant_error=maxval(abs(op));affine_error=0d0;ncheck=0;ninterface=0
    band=2d0*maxval(mesh%width)
    do d=1,3
       p=mesh%center(d,:);call composite_slopes(mesh,p,gradient,ierr)
       if(ierr/=0)call clean_stop
       target=0d0;target(d)=1d0
       do f=1,mesh%nface
          l=mesh%left(f);r=mesh%right(f)
          if(any(mesh%center(:,l)<=band).or.any(mesh%center(:,l)>=mesh%box-band).or. &
               any(mesh%center(:,r)<=band).or.any(mesh%center(:,r)>=mesh%box-band))cycle
          call composite_face_gradient(mesh,p,gradient,f,vector)
          affine_error=max(affine_error,maxval(abs(vector-target)));ncheck=ncheck+1
          if(mesh%width(l)/=mesh%width(r))ninterface=ninterface+1
       enddo
    enddo
    if(constant_error>1d-12.or.affine_error>1d-9.or.ncheck==0.or.ninterface==0)then
       write(*,*) 'QUMOND composite operator: constant/affine failure',constant_error,affine_error,ninterface
       call clean_stop
    endif
    p=qh_current(mesh%cell,1)
    call composite_apply(mesh,p,op,ierr)
    if(ierr/=0)call clean_stop
    call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
    a0=a0_mond*scale_t**2/scale_l;external=g_ext_mond*scale_t**2/scale_l
    fourpi=4d0*acos(-1d0)
    call composite_phantom(mesh,p,a0,fourpi,external,ph,ierr)
    if(ierr/=0)call clean_stop
    flux_balance=abs(sum(op*mesh%volume))/max(sum(abs(op)*mesh%volume),tiny(1d0))
    phantom_balance=abs(sum(ph*mesh%volume))/max(sum(abs(ph)*mesh%volume),tiny(1d0))
    if(flux_balance>1d-12.or.phantom_balance>1d-12)then
       write(*,*) 'QUMOND composite operator: shared flux balance failure',flux_balance,phantom_balance
       call clean_stop
    endif
    write(*,*) 'RAR_QUMOND_COMPOSITE_V1',nstep_coarse,mesh%n,mesh%nface,ninterface, &
         constant_error,affine_error,flux_balance,phantom_balance
    if(nstep_coarse==0)call qumond_composite_solver_check()
    end associate
  end subroutine qumond_composite_operator_check

  subroutine qumond_composite_solver_check()
    character(len=8)::env
    integer::status,ierr,iterations
    real(dp),allocatable::exact(:),rhs(:),answer(:),potential_n(:),phantom(:),work(:)
    real(dp)::relative,error,twopi,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2
    real(dp)::a0,fourpi,external(3),removed_mean
    env=''
    call get_environment_variable('RAR_QUMOND_COMPOSITE_SOLVER',env,status=status)
    if(status/=0.or.trim(env)/='1')return
    if(mond_mu_type/=1)then
       write(*,*) 'QUMOND composite solver: only simple nu is implemented'
       call clean_stop
    endif
    associate(mesh=>qh_composite_mesh)
    allocate(exact(mesh%n),rhs(mesh%n),answer(mesh%n),potential_n(mesh%n),phantom(mesh%n),work(mesh%n))
    twopi=2d0*acos(-1d0)
    exact=sin(twopi*mesh%center(1,:)/mesh%box)+0.3d0*cos(2d0*twopi*mesh%center(2,:)/mesh%box) &
         +0.2d0*sin(twopi*mesh%center(3,:)/mesh%box)
    exact=exact-sum(exact*mesh%volume)/sum(mesh%volume)
    call composite_apply(mesh,exact,rhs,ierr)
    if(ierr/=0)call clean_stop
    answer=0d0
    call composite_solve(mesh,rhs,answer,1d-9,1200,40,iterations,relative,ierr)
    error=sqrt(sum(mesh%volume*(answer-exact)**2)/sum(mesh%volume*exact**2))
    write(*,*) 'RAR_QUMOND_SOLVER_V1',0,mesh%n,iterations,relative,error,ierr
    if(ierr/=0.or.error>1d-6)then
       write(*,*) 'QUMOND composite solver: manufactured recovery failed'
       call clean_stop
    endif
    answer=0d0
    call composite_solve(mesh,rhs,answer,1d-12,1,1,iterations,relative,ierr)
    if(ierr/=2.or.relative<=1d-12)then
       write(*,*) 'QUMOND composite solver: nonconvergence was not rejected'
       call clean_stop
    endif
    work=1d0;answer=0d0
    call composite_solve(mesh,work,answer,1d-9,10,5,iterations,relative,ierr)
    if(ierr/=4)then
       write(*,*) 'QUMOND composite solver: incompatible source was not rejected'
       call clean_stop
    endif
    write(*,*) 'RAR_QUMOND_SOLVER_REJECTION_V1',2,4
    fourpi=4d0*acos(-1d0)
    removed_mean=sum(qh_rho_newton(mesh%cell)*mesh%volume)/sum(mesh%volume)
    rhs=fourpi*(qh_rho_newton(mesh%cell)-removed_mean)
    potential_n=qh_current(mesh%cell,1)
    call composite_solve(mesh,rhs,potential_n,1d-9,1200,40,iterations,relative,ierr)
    write(*,*) 'RAR_QUMOND_SOLVER_V1',1,mesh%n,iterations,relative,removed_mean,ierr
    if(ierr/=0)then
       write(*,*) 'QUMOND composite solver: Newtonian stage failed'
       call clean_stop
    endif
    call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
    a0=a0_mond*scale_t**2/scale_l;external=g_ext_mond*scale_t**2/scale_l
    call composite_phantom(mesh,potential_n,a0,fourpi,external,phantom,ierr)
    if(ierr/=0)call clean_stop
    rhs=rhs+fourpi*phantom
    rhs=rhs-sum(rhs*mesh%volume)/sum(mesh%volume)
    answer=potential_n
    call composite_solve(mesh,rhs,answer,1d-9,1200,40,iterations,relative,ierr)
    write(*,*) 'RAR_QUMOND_SOLVER_V1',2,mesh%n,iterations,relative, &
         sum(phantom*mesh%volume),ierr
    if(ierr/=0)then
       write(*,*) 'QUMOND composite solver: QUMOND stage failed'
       call clean_stop
    endif
    end associate
  end subroutine qumond_composite_solver_check

  real(dp) function qumond_history_value(cell,level,tfrac) result(value)
    integer,intent(in)::cell,level
    real(dp),intent(in)::tfrac
    integer::stage
    if(.not.qh_enabled)then
       value=phi(cell)+(phi(cell)-phi_old(cell))*tfrac
       return
    endif
    stage=qh_stage
    if(stage<1.or.stage>2.or.level<levelmin.or.level>nlevelmax)call clean_stop
    if(cell<1.or.cell>size(phi))call clean_stop
    if(qh_cell_level(cell)/=level.or..not.qh_valid(stage,level))then
       write(*,*) 'QUMOND stage history: unavailable same-stage coarse value',stage,level,cell
       call clean_stop
    endif
    if(qh_epoch(stage,level)/=nstep_coarse)then
       write(*,*) 'QUMOND stage history: stale coarse epoch'
       call clean_stop
    endif
    value=qh_current(cell,stage)+(qh_current(cell,stage)-qh_previous(cell,stage))*tfrac
  end function qumond_history_value


  subroutine poisson_source_mean(ilevel)
#include "amr_index.h"
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer,intent(in)::ilevel
    integer::i,ind,cell,info
    real(dp)::local_sum(2),global_sum(2)
    local_sum=0d0
    do i=1,active(ilevel)%ngrid
       do ind=1,twotondim
          cell=ICELL_OF(active(ilevel)%igrid(i),ind)
          local_sum(1)=local_sum(1)+rho(cell)
          local_sum(2)=local_sum(2)+1d0
       enddo
    enddo
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(local_sum,global_sum,2,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
    global_sum=local_sum
#endif
    if(global_sum(2)<=0.0d0)then
       write(*,*) 'ERROR: Poisson source mean requires active cells'
       call clean_stop
    end if
    rho_tot=global_sum(1)/global_sum(2)
  end subroutine poisson_source_mean

  subroutine bimond_prepare_difference(ilevel)
#include "amr_index.h"
    integer,intent(in)::ilevel
    integer::i,ind,cell
    call make_virtual_reverse_dp(bimond_rho_twin(1),ilevel)
    call make_virtual_fine_dp(bimond_rho_twin(1),ilevel)
    call make_virtual_reverse_dp(bimond_rho_ordinary(1),ilevel)
    call make_virtual_fine_dp(bimond_rho_ordinary(1),ilevel)
    do i=1,active(ilevel)%ngrid
       do ind=1,twotondim
          cell=ICELL_OF(active(ilevel)%igrid(i),ind)
          rho(cell)=bimond_rho_ordinary(cell)-bimond_rho_twin(cell)
       enddo
    enddo
    call make_virtual_fine_dp(rho(1),ilevel)
    call poisson_source_mean(ilevel)
  end subroutine bimond_prepare_difference

  subroutine bimond_prepare_ordinary(ilevel)
#include "amr_index.h"
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer,intent(in)::ilevel
    integer::i,ind,cell,info
    real(dp)::local_sum(2),global_sum(2)
    local_sum=0d0
    ! compute_mond_phantom_density has added rho_ph to the signed source.
    ! The Poisson backends restore their mean-subtracted rho before return.
    do i=1,active(ilevel)%ngrid
       do ind=1,twotondim
          cell=ICELL_OF(active(ilevel)%igrid(i),ind)
          bimond_rho_phantom(cell)=rho(cell)-(bimond_rho_ordinary(cell)-bimond_rho_twin(cell))
          local_sum(1)=local_sum(1)+bimond_rho_phantom(cell)
          local_sum(2)=local_sum(2)+abs(bimond_rho_phantom(cell))
          rho(cell)=bimond_rho_ordinary(cell)+bimond_rho_phantom(cell)
       enddo
    enddo
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(local_sum,global_sum,2,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
    global_sum=local_sum
#endif
    if(myid==1)write(*,'(A,2ES24.15)') ' BIMOND phantom source sum, absolute sum: ',global_sum
    if(abs(global_sum(1))>1d-10*max(global_sum(2),tiny(1d0)))then
       if(myid==1)write(*,'(A)') 'ERROR: BIMOND periodic phantom source has a nonzero mean'
       call clean_stop
    endif
    call make_virtual_fine_dp(rho(1),ilevel)
    call poisson_source_mean(ilevel)
  end subroutine bimond_prepare_ordinary

  subroutine bimond_finish_fields(ilevel)
#include "amr_index.h"
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer,intent(in)::ilevel
    integer::i,ind,cell,idim,info
    real(dp)::acc_local,acc_global
    bimond_f_twin=f-bimond_f_difference
    do idim=1,ndim
       call make_virtual_fine_dp(bimond_f_twin(1,idim),ilevel)
    enddo
    acc_local=0d0
    do i=1,active(ilevel)%ngrid
       do ind=1,twotondim
          cell=ICELL_OF(active(ilevel)%igrid(i),ind)
          acc_local=max(acc_local,sqrt(sum(f(cell,:)**2)),sqrt(sum(bimond_f_twin(cell,:)**2)))
       enddo
    enddo
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(acc_local,acc_global,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,info)
#else
    acc_global=acc_local
#endif
    bimond_acceleration_max=acc_global
    bimond_fields_ready=.true.
  end subroutine bimond_finish_fields

end module poisson_commons
