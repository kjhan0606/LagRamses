module amr_parameters

  ! Define real types
  integer,parameter::sp=kind(1.0E0)
#ifndef NPRE
  integer,parameter::dp=kind(1.0E0) ! default
#else
#if NPRE==4
  integer,parameter::dp=kind(1.0E0) ! real*4
#else
  integer,parameter::dp=kind(1.0D0) ! real*8
#endif
#endif
#ifdef QUADHILBERT
  integer,parameter::qdp=kind(1.0_16) ! real*16
#else
  integer,parameter::qdp=kind(1.0_8) ! real*8
#endif
  integer,parameter::MAXOUT=1000
  integer,parameter::MAXLEVEL=100
  
  ! Define integer types (for particle IDs mostly)
  integer,parameter::i4b=4
#ifndef LONGINT
  integer,parameter::i8b=4  ! default long int are short int
#else
  integer,parameter::i8b=8  ! long int are long int
#endif

  ! Number of dimensions
#ifndef NDIM
  integer,parameter::ndim=1
#else
  integer,parameter::ndim=NDIM
#endif
  integer,parameter::twotondim=2**ndim
  integer,parameter::threetondim=3**ndim
  integer,parameter::twondim=2*ndim

  ! Vectorization parameter
#ifndef NVECTOR
  integer,parameter::nvector=500  ! Size of vector sweeps
#else
  integer,parameter::nvector=NVECTOR
#endif

  integer, parameter :: nstride = 65536

  ! Run control
  logical::verbose =.false.   ! Write everything
  logical::hydro   =.false.   ! Hydro activated
  logical::pic     =.false.   ! Particle In Cell activated
  logical::poisson =.false.   ! Poisson solver activated
  logical::cosmo   =.false.   ! Cosmology activated
  logical::star    =.false.   ! Star formation activated
  logical::sink    =.false.   ! Sink particles activated
  logical::sinkprops=.false.  ! Write sink properties at each coarse step
  ! The only user-facing local-radiation transport selector. The legacy
  ! rt/aton booleans are retained solely for rejecting active old namelists;
  ! they are never independent runtime controls.
  character(len=16)::radiation_transport='none'
  logical::rt      =.false.   ! Internal dispatch flag derived from selector
  ! Internal SNRT representation.  A nonblank value read from an old
  ! namelist is rejected; read_params sets this from radiation_transport.
  character(len=16)::snrt_transport_model=''
  integer::snrt_moment_order=3 ! M1--M5: 4/9/16/25/36 real harmonics
  logical::debug   =.false.   ! Debug mode activated
  logical::static  =.false.   ! Static mode activated
  logical::tracer  =.false.   ! Tracer particles activated
  logical::lightcone=.false.  ! Enable lightcone generation
  logical::clumpfind=.false.  ! Enable clump finder
  logical::aton=.false.       ! Internal dispatch flag derived from selector

  ! GPU acceleration (requires USE_CUDA compilation)
  logical::gpu_hydro=.true.    ! GPU hydro solver (hybrid CPU/GPU).
                               ! On by default: gpu_auto_tune benchmarks both
                               ! paths and keeps whichever is faster.
  logical::gpu_poisson=.false. ! GPU Poisson MG for AMR levels
  logical::gpu_fft=.false.     ! cuFFT direct solve for uniform base level
  logical::gpu_sink=.false.    ! Retained for namelist compatibility only.
                               ! No equivalent CUDA AGN feedback path exists;
                               ! this is not a backend selector.
  logical::gpu_scalar=.true.   ! GPU nGR scalar-field Newton-GS sweeps.
                               ! On by default: measured 1.8x (f(R), 6-point) to
                               ! 13.7x (Galileon, 18-point) on an A100, and the
                               ! solve falls back to the CPU without a GPU.
  logical::gpu_particle=.true. ! GPU particle CIC kick/drift + CIC deposit.
                               ! On by default: pm_gpu_min_part below keeps
                               ! small runs on the CPU, and a build without
                               ! USE_CUDA disables it silently.
  integer::pm_gpu_min_part=100000 ! Particles per level below which the
                                 ! particle GPU path is skipped. At 20k-40k
                                 ! per level per rank the GPU only broke even
                                 ! (A100, 64^3 zoom), so the default sits well
                                 ! above that; measure the crossover on the
                                 ! production configuration and adjust.
  logical::gpu_auto_tune=.true.! Auto-tune CPU vs GPU (disable for benchmarks)
  integer::n_cuda_streams=1   ! Number of CUDA streams (runtime, max 16)

  ! FFTW3 CPU direct Poisson solver (requires USE_FFTW compilation)
  logical::use_fftw=.true.     ! Project baseline: direct solve on uniform base level

  ! Multigrid merged red/black smoother
  ! .true.  -> GPU MG performs red then black with a single phi communication
  !            after both colours (faster, residual depends on rank decomposition)
  ! .false. -> GPU MG communicates phi between red and black, restoring bitwise
  !            independence of the residual from the rank count (slightly slower)
  logical::mg_merged_rb=.true.

  ! Power spectrum measurement at output time (requires USE_FFTW)
  logical::dump_pk=.false.     ! Dump P(k) at each output snapshot

  ! Exchange method auto-tune (P2P vs K-Section hierarchical)
  ! 'auto': auto-tune per component, 'p2p': force P2P, 'ksection': force K-Section
  character(len=16)::exchange_method='auto'

  ! Auto-tune state per exchange component:
  !   1=fine_dp, 2=fine_int, 3=reverse_dp, 4=reverse_int,
  !   5=fine_int_pair, 6=fine_dp_bulk, 7=reverse_dp_bulk, 8=reserved
  integer, parameter :: NXCHG_COMP = 8
  integer  :: xchg_phase(NXCHG_COMP) = 0       ! 0=test_p2p, 1=test_ksec, 2=running, 3=probing
  real(dp) :: xchg_time_p2p(NXCHG_COMP) = 0.0  ! accumulated P2P time (phase 0)
  real(dp) :: xchg_time_ksec(NXCHG_COMP) = 0.0 ! accumulated K-Section time (phase 1)
  integer  :: xchg_ncall(NXCHG_COMP) = 0       ! call count per phase
  integer  :: xchg_chosen(NXCHG_COMP) = 0      ! 0=p2p, 1=ksection
  integer, parameter :: XCHG_NTRIAL = 50       ! calls per initial trial phase

  ! Continuous adaptive auto-tune parameters
  integer, parameter :: XCHG_NRECHECK = 500    ! re-check interval (calls in phase 2)
  integer, parameter :: XCHG_NPROBE = 20       ! probe calls in phase 3
  real(dp),parameter :: XCHG_EMA_ALPHA = 0.05  ! EMA smoothing factor
  real(dp),parameter :: XCHG_SWITCH_MARGIN=0.20! switch if probe is 20% faster
  real(dp) :: xchg_ema(NXCHG_COMP) = 0.0       ! EMA of current method time
  real(dp) :: xchg_probe_sum(NXCHG_COMP) = 0.0 ! accumulated probe time
  integer  :: xchg_run_count(NXCHG_COMP) = 0   ! calls since last re-check (phase 2)
  integer  :: xchg_nswitch(NXCHG_COMP) = 0     ! total switches made
  integer  :: xchg_recheck_interval(NXCHG_COMP) = 0 ! current re-check interval (with backoff)

  ! Mesh parameters
  integer::geom=1             ! 1: cartesian, 2: cylindrical, 3: spherical
  integer::nx=1,ny=1,nz=1     ! Number of coarse cells in each dimension
  integer::levelmin=1         ! Full refinement up to levelmin
  integer::nlevelmax=1        ! Maximum number of level
  integer::nlevel_collapse=0  ! Free-collapse levels above nlevelmax_part
                              ! before the cosmological aexp holdback applies
  integer::ngridmax=0         ! Maximum number of grids
  integer::amr_block_size=0   ! Number of grids per block in cell indexing
  integer,dimension(1:MAXLEVEL)::nexpand=1 ! Number of mesh expansion
  integer::nexpand_bound=1    ! Number of mesh expansion for virtual boundaries
  real(dp)::boxlen=1.0D0      ! Box length along x direction
  character(len=128)::ordering='hilbert'
  logical::cost_weighting=.true. ! Apply AMR subcycle weights in work-balance mode
  ! Recursive bisection tree parameters
  integer::nbilevelmax=1      ! Max steps of bisection partitioning
  integer::nbinodes=3         ! Max number of internal nodes
  integer::nbileafnodes=2     ! Max number of leaf (terminal) nodes
  real(dp)::bisec_tol=0.05d0  ! Tolerance for bisection load balancing
  logical::use_cpubox_decomp=.false. ! True for bisection or ksection
  logical::memory_balance=.true.     ! Memory-based load balancing
  ! Avoid linked-list walks in memory balance by preserving each grid's exact
  ! direct-leaf total and approximating only its within-grid distribution.
  logical::memory_balance_fast_particles=.false.
  ! Optional parent-at-a-time particle relink during tree rebuild.
  ! Keep the exact remove/add path as the conservative default.
  logical::particle_tree_fast_relink=.false.
  integer::particle_tree_fast_relink_maxlevel=4
  integer::mem_weight_grid=0          ! 0 = auto from nvar; >0 = user override
  integer::mem_weight_part=12        ! Memory per particle in dp-equivalents
  integer::mem_weight_sink=500      ! Computational weight per sink particle
  real(dp)::lb_grid_headroom=0.85d0   ! load-balance grid-count safety margin (fraction of ngridmax)
  real(dp)::lb_remap_fraction=1.0d0   ! fraction of requested boundary motion used by current remap
  integer::work_weight_grid=80       ! Work proxy per complete AMR grid
  integer::work_weight_part=1        ! Work proxy per particle in its leaf cell
  integer::work_weight_sidm_pair=8   ! Extra work per sampled SIDM pair
  real(dp)::time_balance_alpha=0d0  ! Blend measured process-CPU level cost into work model
  real(dp)::ksec_level_balance_alpha=0d0 ! K-section scalar/level-minimax blend (0=legacy)
  real(dp)::ksec_level_min_fraction=0.03d0 ! Ignore levels below this node-cost fraction
  integer::ksec_level_bins=2048      ! Coarse bins for level-aware K-section wall search
  integer::lb_timing_interval=4      ! Measure rank x level work every N coarse steps
  integer::timer_report_interval=0   ! Periodic phase timer table; 0 disables
  real(dp)::lb_timing_ema_alpha=0.25d0 ! EMA update fraction for timing/imbalance
  integer::lb_remap_min_interval=8   ! Minimum coarse steps between auto remaps
  integer::lb_remap_horizon=16       ! Steps over which predicted savings repay remap
  real(dp)::lb_remap_safety=1.20d0   ! Require benefit > safety times remap cost
  logical::lb_force_remap=.false.    ! Job-control request, consumed at next coarse AMR entry

  ! Step parameters
  integer::nrestart=0         ! New run or backup file number
!jhshin1
  integer::nrestart_quad=0    ! Restart with double precision Hilbert keys
  logical::restart_remap=.false. ! Force load balance on restart
!jhshin2
  integer::nstepmax=1000000   ! Maximum number of time steps
  integer::ncontrol=1         ! Write control variables
  integer::fbackup=1000000    ! Backup data to disk
  integer::nremap=5           ! Load balancing frequency (0: never, 5: optimal)
  real(dp)::remap_thresh=0.05d0 ! Weight inhomogeneity threshold for auto remap (5%)
  integer::varcpu_chunk_nfile=0 ! Chunked varcpu restart: 0=all-at-once, N>0=files per chunk

  ! Output parameters
  integer::iout=1             ! Increment for output times
  integer::ifout=1            ! Increment for output files
  integer::iback=1            ! Increment for backup files
  integer::noutput=1          ! Total number of outputs
  integer::foutput=1000000    ! Frequency of outputs
  integer::output_mode=0      ! Output mode (for hires runs)
  logical::match_aout=.false. ! Shorten cosmological coarse steps to hit aout
  logical::gadget_output=.false. ! Output in gadget format
  logical::output_now=.false. ! write output next step
  character(LEN=128)::jobcontrolfile='jobcontrol.txt'  ! Job control file for runtime stop/output
  character(len=10)::informat  = 'original'  ! 'original' or 'hdf5'
  character(len=10)::outformat = 'original'  ! 'original' or 'hdf5'
!jhshin1
  real(dp)::walltime_hrs=-1.  ! Wallclock time for submitted job
  real(dp)::minutes_dump=1.   ! Dump an output minutes before walltime ends
!jhshin2

  ! Lightcone parameters
 ! real(dp)::thetay_cone=12.5
 ! real(dp)::thetaz_cone=12.5
  real(dp)::zmax_cone=200.
!jaehyun1
  integer::elongated_axis_cone1=1
  real(dp),dimension(1:3)::observer_cone1=(/0.5,0.5,0.5/)
  real(dp),dimension(1:3)::minboxr_cone1=(/0.,0.,0./)
  real(dp),dimension(1:3)::maxboxr_cone1=(/1.,1.,1./)
  integer::elongated_axis_cone2=-1
  real(dp),dimension(1:3)::observer_cone2=(/0.5,0.5,0.5/)
  real(dp),dimension(1:3)::minboxr_cone2=(/0.,0.,0./)
  real(dp),dimension(1:3)::maxboxr_cone2=(/1.,1.,1./)

  ! Dumping sphereical region parameters
  logical::spherical_region=.false.  ! Enable dumping spheircal region subroutines
  real(dp),dimension(1:3)::scenter1=(/0.1,0.1,0.1/)
  real(dp),dimension(1:3)::scenter2=(/0.2,0.2,0.2/)
  real(dp),dimension(1:3)::scenter3=(/0.3,0.3,0.3/)
  real(dp),dimension(1:3)::scenter4=(/0.4,0.4,0.4/)
  real(dp),dimension(1:3)::scenter5=(/0.5,0.5,0.5/)
  real(dp)::sradius1=0.02
  real(dp)::sradius2=0.02
  real(dp)::sradius3=0.02
  real(dp)::sradius4=0.02
  real(dp)::sradius5=0.02

!jaehyun2




  ! Cosmology and physical parameters
  real(dp)::boxlen_ini        ! Box size in h-1 Mpc
  real(dp)::omega_b=0.0D0     ! Omega Baryon
  real(dp)::omega_m=1.0D0     ! Omega Matter
  real(dp)::omega_l=0.0D0     ! Omega Lambda
  real(dp)::omega_k=0.0D0     ! Omega Curvature
  real(dp)::omega_nu=0.0D0    ! Omega Neutrino (massive)
  real(dp)::w0    =-1.0D0     ! DE equation of state w0 (CPL: w=w0+wa*(1-a))
  real(dp)::wa    = 0.0D0     ! DE equation of state wa (CPL)
  real(dp)::cs2_de= 0.0D0     ! DE sound speed squared (c_s^2)
  logical ::de_perturb=.false. ! Enable DE perturbation in Poisson solver
  character(LEN=256)::de_table=''  ! Path to CAMB DE transfer function table
  ! Neutrino linear response
  logical::use_neutrino=.false.          ! Enable neutrino linear response in Poisson solver
  character(LEN=256)::neutrino_table=''  ! Path to CAMB transfer function table
  real(dp)::h0     =1.0D0     ! Hubble constant in km/s/Mpc
  real(dp)::aexp   =1.0D0     ! Current expansion factor
  real(dp)::hexp   =0.0D0     ! Current Hubble parameter
  real(dp)::texp   =0.0D0     ! Current proper time
!jhshin1
  real(dp)::n_sink =-1D0      ! Sink particle density threshold in H/cc
!jhshin2
  real(dp)::rho_sink = -1.D0  ! Sink particle density threshold in g/cc
  real(dp)::d_sink = -1.D0    ! Sink particle density threshold in user units
  real(dp)::m_star =-1.0      ! Star particle mass in units of mass_sph
  real(dp)::n_star =0.1D0     ! Star formation density threshold in H/cc
  real(dp)::t_star =0.0D0     ! Star formation time scale in Gyr
  real(dp)::eps_star=0.0D0    ! Star formation efficiency (0.02 at n_star=0.1 gives t_star=8 Gyr)
  real(dp)::T2_star=0.0D0     ! Typical ISM polytropic temperature
  real(dp)::g_star =1.6D0     ! Typical ISM polytropic index
  real(dp)::jeans_ncells=-1   ! Jeans polytropic EOS
  real(dp)::eeos_poly_coeff=0d0 ! Polytropic floor: e_floor = coeff * rho^alpha (code units)
  real(dp)::eeos_poly_alpha=0d0 ! Polytropic floor exponent (g_star or 2 for jeans_ncells)
  real(dp)::del_star=2.D2     ! Minimum overdensity to define ISM
  real(dp)::f_ek   =1.0D0     ! Supernovae kinetic energy fraction (only between 0 and 1)
  real(dp)::rbubble=0.0D0     ! Supernovae superbubble radius in pc
  real(dp)::f_w    =0.0D0     ! Supernovae mass loading factor
  integer ::ndebris=1         ! Supernovae debris particle number
  real(dp)::mass_gmc=-1.0     ! Stochastic exploding GMC mass
  real(dp)::z_ave  =0.0D0     ! Average metal abundance
  real(dp)::B_ave  =0.0D0     ! Average magnetic field
  real(dp)::z_reion=8.5D0     ! Reionization redshift
  real(dp)::T2_start          ! Starting gas temperature
!jhshin1
  real(dp)::T2max= 1d50       ! Temperature ceiling for cooling_fine
!jhshin2
  real(dp)::t_diss =20.0D0    ! Dissipation timescale for feedback
  real(dp)::t_sne =10.0D0     ! Supernova blast time
  real(dp)::J21    =0.0D0     ! UV flux at threshold in 10^21 units
  real(dp)::a_spec =1.0D0     ! Slope of the UV spectrum
  real(dp)::beta_fix=0.0D0    ! Pressure fix parameter
  real(dp)::kappa_IR=0d0      ! IR dust opacity
  real(dp)::ind_rsink=4.0d0   ! Number of cells defining the radius of the sphere where AGN feedback is active
  real(dp)::ir_eff=0.75       ! efficiency of the IR feedback (only when ir_feedback=.true.)
!jhshin1
  real(dp)::sf_trelax=0.0D0  ! Relaxation time for star formation (cosmo=.false.only)
  integer::sf_model=3         ! Virial star formation model
!jhshin2
  real(dp)::f_ekAGN=1.0D0     ! AGN kinetic energy fraction (only between 0 and 1)
  real(dp)::rAGN   =0.0D0     ! AGN superbubble radius in kpc
  real(dp)::eAGN_K =1d0       ! AGN energy efficiency in Radio mode 
  real(dp)::eAGN_T =0.15d0    ! AGN energy efficiency in Quasar mode
  real(dp)::TAGN   =0.0d0     ! AGN temperature floor for energy release in Quasar mode
  real(dp)::T2maxAGN=1d10     ! Maximum temperature allowed after AGN energy input 
  real(dp)::jetfrac=0.0d0     ! Fraction of accreted mass before releasing jet AGN energy
  real(dp)::Mseed  =1.0d5     ! Mass of the initial sink particle in solar mass
  real(dp)::boost_acc=2.0d0   ! Boost power factor for the accretion rate
  real(dp)::boost_drag=2.0d0  ! Boost power factor for drag force
  real(dp)::r_gal  =1.0d2     ! SMBH sphere radius of influence in kpc
  real(dp)::sigmav_max=10d15  ! Maximum relative velocity in the Bondi accretion rate in kpc
  real(dp)::mloadAGN=1d2      ! Mass loading factor of the jet
  real(dp)::f_bondi=1d0       ! Fraction of the Bondi rate
  real(dp)::maxspin=0.998d0   ! Maximum spin amplitude
  real(dp)::X_floor=1.0d-2    ! radio/quasar floor
  real(dp)::rmerge=1.0d0      ! Number of dx_min to allow for BH coalescence
  real(dp)::star_ratio_floor=0.25d0
  real(dp)::d_jeans_thre=0.d0 ! Gas density threshold to trigger Jeans-based refinement criterion
  logical ::smbh_capture_ledger=.true. ! Log complete pre-compaction sink groups
  character(len=256)::smbh_capture_ledger_file='smbh_capture_ledger_v1.jsonl'
  ! Immutable CDM zoom input attestations.  These remain blank for ordinary
  ! runs; a non-compacting zoom supplies all five SHA-256 values in its input.
  character(len=64)::cdm_zoom_plan_manifest_sha256=''
  character(len=64)::cdm_zoom_capture_event_sha256=''
  character(len=64)::cdm_zoom_host_orbit_initial_conditions_sha256=''
  character(len=64)::cdm_zoom_initial_conditions_sha256=''
  character(len=64)::cdm_zoom_sink_initial_conditions_sha256=''
  ! Common CDM/SIDM/FDM zoom identity.  A materialized model-specific run
  ! supplies these values so every normal-output sidecar can attest its exact
  ! manifest case and capture/input package without changing the dynamics.
  character(len=64)::model_zoom_manifest_sha256=''
  character(len=256)::model_zoom_case_id=''
  character(len=64)::model_zoom_capture_event_sha256=''
  character(len=64)::model_zoom_initial_conditions_sha256=''
  character(len=64)::model_zoom_baryon_configuration_sha256=''
  character(len=64)::model_zoom_sink_initial_conditions_sha256=''
  logical ::agn_coarse_dump=.true. ! Log one physical-state row per AGN/coarse step
  character(len=256)::agn_coarse_dump_file='agn_coarse_state_v1.jsonl'

  logical ::self_shielding=.false.
  logical ::pressure_fix=.false.
  logical ::nordlund_fix=.true.
  logical ::cooling=.false.
  logical ::neq_chem=.false.  ! Non-equilbrium chemistry activated
  logical ::isothermal=.false.
  logical ::metal=.false.
  logical ::haardt_madau=.false.
  logical ::delayed_cooling=.false.
  logical ::smbh=.false.
  logical ::agn=.false.
  logical::convert_birth_times=.false. ! Convert stellar birthtimes: conformal-> proper
!jhshin2
  logical ::ir_feedback=.false. ! Activate ir feedback from accreting sinks
!jhshin1
  logical ::sf_virial=.false.   ! Activate SF Virial criterion
  logical ::sf_birth_properties=.true. ! Output birth properties of stars
!jhshin2
  logical ::bondi=.true.      ! Activate Bondi accretion onto sink particle 
  logical ::sink_AGN=.false.  ! Activate AGN feedback on sink particles
  logical ::drag=.false.      ! Activate drag force
  logical ::random_jet=.false.
  logical ::spin_bh=.true.
  logical ::vrel_merge=.true.
  logical ::bhspinmerge=.true.
  logical ::selfgrav=.true.
  logical ::mad_jet=.false.

  ! Cooling method selection (runtime namelist)
  ! 'original': RAMSES solve_cooling (default)
  ! 'exact'   : Eunha exact_integrate (Grackle + Townsend)
  ! 'compare' : run both, use original for physics, report diagnostics
  character(LEN=16)::cooling_method='original'
  ! Original solver limits a substep's fractional temperature change by
  ! approximately 1/varmax. Keep its historical value unless tightened.
  real(dp)::cooling_varmax=4d0
  logical::cooling_extended_iterations=.false. ! native solver only, 1024 instead of 500
  character(LEN=256)::grackle_table='grackle_multi_z.bin'

  ! SIDM (Self-Interacting Dark Matter) parameters
  logical ::sidm=.false.            ! Enable SIDM Monte Carlo scattering
  real(dp)::sidm_cross_section=1.0d0 ! sigma/m [cm^2/g] (sigma_0 for velocity-dependent)
  integer ::sidm_npart_min=2         ! Minimum DM particles per cell for scattering
  ! Velocity-dependent cross-section: 'constant', 'yukawa', 'power_law'
  character(len=16)::sidm_type='constant'
  real(dp)::sidm_v0=100.0d0         ! Reference velocity [km/s] for yukawa/power_law
  real(dp)::sidm_power=-4.0d0       ! Power-law index (only for 'power_law')
  ! Timestep constraint
  real(dp)::sidm_courant=0.1d0      ! Max allowed scattering probability per step
  real(dp),dimension(1:MAXLEVEL)::sidm_Pmax=0.0d0  ! Max P per level (runtime)
  logical::sidm_estimator_diagnostics=.false. ! Emit AMR estimator diagnostics
  ! Angular distribution: 'isotropic' or 'rutherford'
  character(len=16)::sidm_angular='isotropic'
  real(dp)::sidm_epsilon=0.01d0     ! Rutherford regularization (small=forward-peaked)
  ! Inelastic scattering (iSIDM)
  logical ::sidm_inelastic=.false.  ! Enable inelastic scattering
  real(dp)::sidm_delta=0.0d0        ! Mass splitting delta [keV] (2-state shortcut)
  real(dp)::sidm_frac_excited=0.0d0 ! Initial excited DM fraction (2-state shortcut)
  ! Multi-state iSIDM (N>2): energy levels E_0=0 < E_1 < E_2 < ... [keV]
  integer ::sidm_nstates=2           ! Number of DM states (>=2)
  real(dp),dimension(0:9)::sidm_energy=0.0d0   ! State energies [keV]
  real(dp),dimension(0:9)::sidm_frac_init=0.0d0 ! Initial population fractions
  real(dp)::sidm_mchi=1.0d0          ! DM particle mass [GeV/c^2] (iSIDM kinematics)
  ! Dark phase transition: sigma(v,a) = sigma(v) * g(a)
  character(len=16)::sidm_a_type='none'   ! 'none','step','sigmoid'
  real(dp)::sidm_a_transition=0.5d0       ! Scale factor of transition
  real(dp)::sidm_sigma_ratio=10.0d0       ! sigma_after / sigma_before
  real(dp)::sidm_a_width=0.05d0           ! Sigmoid transition width
  ! Dissipative SIDM (dSIDM)
  real(dp)::sidm_fdiss=0.0d0          ! Dissipation fraction per scatter [0,1)
  ! Pathological-pair rejection: reject scatter if pair v_rel exceeds this cap
  real(dp)::sidm_vrel_max=3.0d9       ! Max physical |v_rel| [cm/s] (~30000 km/s; 0 disables)
  ! DM-baryon drag (IDM)
  logical ::sidm_baryon=.false.        ! Enable DM-baryon drag force
  real(dp)::sidm_baryon_sigma=1.0d0    ! sigma_DM-b / m_DM [cm^2/g]
  real(dp)::sidm_baryon_power=0.0d0    ! velocity power law: sigma ~ v^n (0=constant)

  ! Atomic Dark Matter (aDM) parameters
  logical ::use_adm=.false.           ! Enable atomic dark matter
  real(dp)::adm_alpha=0.01d0          ! Dark fine-structure constant
  real(dp)::adm_mp=1.0d0              ! Dark proton mass [GeV]
  real(dp)::adm_me_ratio=0.01d0       ! m_e'/m_p' ratio
  real(dp)::adm_xi=0.5d0              ! T_dark/T_CMB ratio at recoupling
  real(dp)::adm_cross_section=1.0d0   ! sigma/m for aDM [cm^2/g] (Coulomb)
  real(dp)::adm_T_init=1.0d0          ! Initial dark temperature [K] for new runs
  real(dp)::adm_T_floor=1.0d0         ! Numerical dark-temperature floor [K]
  logical ::adm_adiabatic=.true.      ! Apply u_D proportional to a^-2 in cosmological runs
  logical ::adm_hpm=.false.           ! Particle-mesh ADM pressure closure (controlled approximation)
  real(dp)::adm_hpm_gamma=5.0d0/3.0d0 ! Adiabatic index used by the HPM pressure closure
  real(dp)::adm_hpm_courant=0.25d0    ! HPM sound-crossing CFL factor
  logical ::adm_mol=.false.           ! Enable dark molecular (H2') line cooling
  real(dp)::adm_fH2=1.0d-3            ! Equilibrium dark-H2 fraction (n_H2'/n_neutral)

  ! Fuzzy Dark Matter (FDM) Schrödinger-Poisson parameters
  logical ::use_fdm=.false.           ! Enable FDM (Schrödinger-Poisson)
  real(dp)::m_axion=1.0d-22           ! Axion mass [eV]
  real(dp)::fdm_courant=0.5d0         ! CFL factor for SP kinetic step
  real(dp)::fdm_wave_courant=-1.0d0  ! Negative selects the shared FDM Courant factor
  integer ::fdm_nrefine_dB=4          ! Min cells per de Broglie wavelength
  logical ::fdm_hybrid=.false.        ! Hybrid: FDM + N-body particles (stars/sinks)
  ! Write raw wave/provenance diagnostics at selected outputs. Disabled by
  ! default; this changes no force or dynamical subgrid calculation.
  logical ::fdm_outer_ledger=.false.
  integer ::fdm_density_projection_level=0 ! Scheduled uniform-wave mass projection instead of a restart dump
  ! Opt-in, all-wave dual-soliton seed for controlled pure-FDM merger zooms.
  ! Centres and core radii are fractions of the periodic box length; velocities
  ! are code-coordinate velocities.  Sink initial conditions remain the
  ! existing two-row ic_sink input and are never manufactured here.
  logical ::fdm_dual_soliton_ic=.false.
  logical ::fdm_direct_wave_ic=.false. ! Read real and imaginary GRAFIC cell amplitudes on a uniform isolated mesh.
  real(dp),dimension(1:2)::fdm_dual_soliton_rho0=0.0d0
  real(dp),dimension(1:2)::fdm_dual_soliton_rc_box=0.0d0
  real(dp),dimension(1:2,1:3)::fdm_dual_soliton_center_box=0.0d0
  real(dp),dimension(1:2,1:3)::fdm_dual_soliton_velocity=0.0d0
  real(dp),dimension(1:2)::fdm_dual_soliton_phase=0.0d0
  real(dp)::fdm_dual_soliton_profile_c=9.1d-2
  integer ::fdm_split_order=2         ! Operator-split order: 2=Strang(DKD), 4=Yoshida
  integer ::fdm_kinetic=0             ! Fine-level drift: 0=explicit subcycled, 1=Crank-Nicolson implicit
  real(dp)::fdm_cn_tol=1.0d-10        ! CN BiCGSTAB relative-residual tolerance (fine-level kinetic drift)
  integer ::fdm_hjm_seed_prolongation=0 ! 1 reconstructs phase, 2 reconstructs phase and density
  logical ::fdm_hjm_transverse_ghost=.false. ! Reconstruct HJM ghost data at the fine transverse offsets
  logical ::fdm_hjm_cn_reflect_probe=.false. ! Diagnostic only: close HJM–wave transport at the interface
  logical ::fdm_fft_uniform_transfer_probe=.false. ! Diagnostic only: preserve patch total with uniform amplitude factor
  logical ::fdm_composite_kinetic=.false. ! Joint two-level wave kinetic update on synchronous leaves
  logical ::fdm_fft_covered_kick_probe=.false. ! Diagnostic only: rotate covered base FFT phases
  integer ::fdm_cost_mode=0           ! Deprecated FDM alias: 0=unchanged, 1=timed work balance
  ! Compute-only counters sampled with the load-balance CPU timer.  They are
  ! diagnostics for calibrating the level model, not direct domain weights.
  integer(kind=8),dimension(1:MAXLEVEL)::lb_cn_matvec_loc=0_8
  integer(kind=8),dimension(1:MAXLEVEL)::lb_cn_iter_loc=0_8
  integer(kind=8),dimension(1:MAXLEVEL)::lb_hjm_subcycle_loc=0_8
  logical ::fdm_use_hjm=.false.        ! Enable hybrid HJM fluid (coarse) + wave (fine)
  integer ::fdm_first_wave_level=0     ! First AMR level using wave solver (0=levelmin+2)
  real(dp)::fdm_hjm_C1=0.03d0         ! Fluid->wave refine: C_Q amplitude-curvature threshold
  real(dp)::fdm_hjm_C2=1.0d0          ! (unused; former phase-curvature threshold, kept for compat)
  real(dp)::fdm_nla=10.0d0            ! Fluid->wave refine: time-to-caustic look-ahead (steps)
  logical::fdm_match_aout=.false.     ! Shrink dt so aexp lands on aout instead of
                                      ! overshooting it. Runs whose timesteps differ
                                      ! (wave dt ~ dx^2 vs fluid dt ~ dx) otherwise dump
                                      ! at different redshifts and cannot be compared
                                      ! epoch by epoch. Off by default: it costs a
                                      ! shortened step before every output.
  logical ::fdm_hjm_qp=.false.        ! Enable quantum pressure on HJM fluid levels (ilevel<first_wave_level)
  real(dp)::fdm_qp_c1max=0.5d0        ! QP validity gate: zero QP where amplitude curvature C1 exceeds this
  real(dp)::fdm_refine_rho_min=8.0d0  ! de Broglie refinement density floor (units of mean)
  ! Matched-refinement control for solver-comparison experiments.  The wave and
  ! fluid arms normally refine on different criteria (de Broglie gradient vs
  ! Madelung nonlinearity), so a three-way comparison measures solver and
  ! refinement policy together.  Setting this true drops both solver-specific
  ! flags and leaves the density criterion, which is common to every arm, so the
  ! arms differ only in how they evolve psi.
  logical ::fdm_refine_matched=.false.

  ! MOND (Modified Newtonian Dynamics) parameters
  logical ::use_mond=.false.             ! Enable QUMOND acceleration correction
  ! Select the alpha+beta=0, beta=1 BIMOND branch in its zero-twin-matter
  ! limit. This is explicitly the QUMOND-equivalent branch; the two-sector
  ! twin-matter solver is not implemented yet.
  logical ::use_bimond=.false.
  logical ::bimond_rational=.false. ! positive EH, nonlinear difference
  logical ::bimond_twin_matter=.false. ! Explicit collisionless twin sector
  logical ::bimond_output_fields=.false. ! Extra source/sector fields in HDF5
  real(dp)::a0_mond=1.2d-8              ! MOND critical acceleration [cm/s^2]
  integer ::mond_mu_type=1               ! 1=simple mu, 2=standard mu
  integer ::mond_type=0                  ! 0=algebraic, 1=full QUMOND (phantom density), 2=AQUAL iterative
  ! AQUAL iteration parameters (mond_type=2)
  integer ::n_iter_mond=10               ! Max AQUAL fixed-point iterations
  real(dp)::mond_eps=1.0d-6             ! AQUAL convergence threshold
  ! External field effect (all mond_types)
  real(dp),dimension(1:3)::g_ext_mond=(/0d0,0d0,0d0/)  ! External field [cm/s^2]

  ! f(R) Hu-Sawicki gravity parameters
  logical ::use_fR=.false.               ! Enable f(R) gravity
  real(dp)::fR0=-1.0d-6                 ! f_{R,0} amplitude (< 0)
  integer ::fR_n=1                       ! Hu-Sawicki power-law index
  integer ::n_iter_fR=200                ! Max Newton-GS iterations per level
  real(dp)::fR_eps=1.0d-5               ! Convergence threshold
  logical ::fR_fft_refined=.false.       ! Opt-in FFT correction on full periodic refined levels

  ! nDGP gravity parameters
  logical ::use_nDGP=.false.             ! Enable nDGP gravity
  real(dp)::omega_rc=0.25d0             ! Omega_rc = 1/(4 r_c^2 H_0^2)
  integer ::nDGP_branch=1               ! 1=normal, -1=self-accelerating
  integer ::n_iter_nDGP=100             ! Max Newton-GS iterations
  real(dp)::nDGP_eps=1.0d-6             ! Convergence threshold

  ! Symmetron gravity parameters
  logical ::use_symmetron=.false.        ! Enable Symmetron scalar field
  real(dp)::a_ssb=0.5d0                 ! SSB scale factor
  real(dp)::beta_symmetron=1.0d0        ! Coupling strength
  real(dp)::L_symmetron=1.0d0           ! Compton wavelength [Mpc/h]
  integer ::n_iter_symmetron=500         ! Max Newton-GS iterations
  real(dp)::symmetron_eps=1.0d-6        ! Convergence threshold

  ! Dilaton gravity parameters (Damour-Polyakov)
  logical ::use_dilaton=.false.          ! Enable environmentally dependent dilaton
  real(dp)::beta_dilaton=1.0d0          ! Coupling strength
  real(dp)::L_dilaton=1.0d0             ! Compton wavelength [Mpc/h]
  real(dp)::a0_dilaton=0.5d0            ! Transition scale factor
  integer ::n_iter_dilaton=100           ! Max Newton-GS iterations
  real(dp)::dilaton_eps=1.0d-6          ! Convergence threshold

  ! Galileon (cubic) gravity parameters
  logical ::use_galileon=.false.         ! Enable cubic Galileon scalar field
  logical ::galileon_tracker=.true.      ! Barreira+13 tracker (parameter-free); F=legacy template
  real(dp)::c2_galileon=-1.0d0          ! Kinetic coefficient (legacy template only)
  real(dp)::c3_galileon=1.0d0           ! Cubic coefficient (legacy template only)
  integer ::n_iter_galileon=1000         ! Max Newton-GS iterations
  real(dp)::galileon_eps=1.0d-6         ! Convergence threshold
  logical ::scalar_solver_strict=.true. ! Stop before applying an unconverged fifth force

  ! Coupled Dark Energy parameters
  logical ::use_coupled_de=.false.       ! Enable DM-DE coupling
  real(dp)::beta_cde=0.1d0              ! DM-DE coupling constant
  logical ::cde_friction=.true.          ! Apply -beta*phidot*v particle friction (needs use_quintessence)
  logical ::cde_vary_mass=.true.         ! Apply DM mass evolution to Poisson source (needs use_quintessence)

  ! Quintessence (field-level scalar DE) parameters
  logical ::use_quintessence=.false.     ! Enable quintessence background
  integer ::quint_pot=1                  ! 1=Ratra-Peebles A*phi^-alpha, 2=exponential A*exp(-lambda*phi)
  integer ::quint_ic_mode=0              ! 0=legacy frozen phi_ini, 1=RP matter-era tracker (phiCDM)
  real(dp)::quint_alpha=1.0d0           ! RP inverse power-law index
  real(dp)::quint_lambda=1.0d0          ! Exponential potential slope
  real(dp)::quint_phi_ini=0.01d0        ! Initial field value [Mpl] at a=1e-6

  ! Purely kinetic k-essence P(X)=-X+X^2 parameters
  logical ::use_kessence=.false.         ! Enable k-essence background
  real(dp)::kes_x0=0.5001d0             ! X(a=1) in M^4 units (>0.5; ->0.5 gives w0->-1)

  ! Generalized Chaplygin gas dark energy: p = -A*rho^{-alpha}
  logical ::use_chaplygin=.false.        ! Enable generalized Chaplygin gas DE
  real(dp)::chaplygin_As=0.75d0          ! A_s = A/rho_de0^(1+alpha), in (0,1); w(a=1)=-A_s
  real(dp)::chaplygin_alpha=1.0d-4       ! GCG index alpha (>=0); small keeps sound-speed oscillations sub-observable

  ! Running vacuum Lambda(H^2) = c0 + nu*H^2 (vacuum-CDM energy exchange)
  logical ::use_rvm=.false.              ! Enable running vacuum
  real(dp)::rvm_nu=0.0d0                 ! Running coefficient nu (0=LCDM); rho_c ~ a^{-3(1-nu)}

  ! Horndeski quasi-static parametrized gravity
  logical ::use_horndeski=.false.        ! Enable mu(a,k)-modified Poisson
  real(dp)::hs_mu0=0.1d0                ! mu(a=1)-1 amplitude
  real(dp)::hs_mass=0.0d0               ! Compton mass [h/Mpc]; 0=scale-independent

  ! Early Dark Energy (Doran-Robbers) parameters
  logical ::use_ede=.false.              ! Enable Early Dark Energy
  real(dp)::omega_ede=0.04d0            ! EDE energy density fraction
  real(dp)::z_ede=3000.0d0              ! EDE injection redshift
  real(dp)::w_ede=0.333d0               ! EDE equation of state

  ! SGS (Sub-Grid Scale) Turbulence model parameters
  logical ::use_sgs=.false.              ! Enable SGS turbulence model
  integer ::isgs=0                       ! Variable index for ρ·e_sgs (set at runtime)
  real(dp)::sgs_C_prod =0.0d0           ! Production coefficient (gravitational)
  real(dp)::sgs_C_diss =2.76d0          ! Dissipation coefficient (C_eps=1.5)
  real(dp)::sgs_C_smag =0.10d0          ! Smagorinsky coefficient (shear production)
  real(dp)::sgs_floor  =1.0d-30         ! Floor value for e_sgs (positivity)
  real(dp)::sgs_cap    =1.0d0           ! Max ratio P_turb/P_thermal (cap)
  real(dp)::sgs_e_init =0.01d0          ! Initial e_sgs/e_thermal at restart from non-SGS
  logical ::sgs_hydro =.false.           ! Add P_turb to Riemann solver (T=full coupling, F=source-only)

!chemo flags and variables
  real(dp)::rcell  =2.0D0     ! Supernovae superbubble radius in cells
  real(dp)::tol    =5.D-6     ! Tolerance factor used in the chemo version
  real(dp)::eps_sn2=1.D-1     ! SNII efficiency           
  real(dp)::eps_sn1=1.D-1     ! SNIa efficiency     
  integer ::nelt   =0         ! Number of chemical elements
  character(len=200) :: yieldtablefilename


  ! Output times
  real(dp),dimension(1:MAXOUT)::aout=1.1       ! Output expansion factors
  real(dp),dimension(1:MAXOUT)::tout=0.0       ! Output times

!yonghwi
  ! Movie
  integer::imovout=0             ! Increment for output times
  integer::imov=1                ! Initialize
!jhshin1
  real(kind=8)::tstartmov=0.,astartmov=0.
!jhshin2
  real(kind=8)::tendmov=0.,aendmov=0.
  real(kind=8),allocatable,dimension(:)::amovout,tmovout
  logical::movie=.false.
!jhshin1
  logical::zoom_only=.false.
!jhshin2
  integer::nw_frame=512 ! prev: nx_frame, width of frame in pixels
  integer::nh_frame=512 ! prev: ny_frame, height of frame in pixels
  integer::levelmax_frame=0
  integer::ivar_frame=1
  real(kind=8),dimension(1:20)::xcentre_frame=0d0
  real(kind=8),dimension(1:20)::ycentre_frame=0d0
  real(kind=8),dimension(1:20)::zcentre_frame=0d0
  real(kind=8),dimension(1:10)::deltax_frame=0d0
  real(kind=8),dimension(1:10)::deltay_frame=0d0
  real(kind=8),dimension(1:10)::deltaz_frame=0d0
!jhshin1
!yonghwi
  real(kind=8),dimension(1:5)::dtheta_camera=0d0
  real(kind=8),dimension(1:5)::dphi_camera=0d0
  real(kind=8),dimension(1:5)::theta_camera=0d0
  real(kind=8),dimension(1:5)::phi_camera=0d0
  real(kind=8),dimension(1:5)::tstart_theta_camera=0d0
  real(kind=8),dimension(1:5)::tstart_phi_camera=0d0
  real(kind=8),dimension(1:5)::tend_theta_camera=0d0
  real(kind=8),dimension(1:5)::tend_phi_camera=0d0
  real(kind=8),dimension(1:5)::focal_camera=0d0
  real(kind=8),dimension(1:5)::dist_camera=0d0
  real(kind=8),dimension(1:5)::ddist_camera=0d0
  real(kind=8),dimension(1:5)::smooth_frame=1d0
  logical,dimension(1:5)::perspective_camera=.false.
!yonghwi
!jhshin2
  character(LEN=5)::proj_axis='z' ! x->x, y->y, projection along z
!jhshin1
  character(LEN=6),dimension(1:5)::shader_frame='square'
!jhshin2
#ifdef SOLVERmhd
  integer,dimension(0:NVAR+6)::movie_vars=0
  character(len=5),dimension(0:NVAR+6)::movie_vars_txt=''
#else
  integer,dimension(0:NVAR+2)::movie_vars=0
  character(len=5),dimension(0:NVAR+2)::movie_vars_txt=''
#endif
!yonghwi

  ! Refinement parameters for each level
  real(dp),dimension(1:MAXLEVEL)::m_refine =-1.0 ! Lagrangian threshold
  real(dp),dimension(1:MAXLEVEL)::r_refine =-1.0 ! Diameter of refinement region
  real(dp),dimension(1:MAXLEVEL)::x_refine = 0.0 ! Center of refinement region
  real(dp),dimension(1:MAXLEVEL)::y_refine = 0.0 ! Center of refinement region
  real(dp),dimension(1:MAXLEVEL)::z_refine = 0.0 ! Center of refinement region
  real(dp),dimension(1:MAXLEVEL)::exp_refine = 2.0 ! Exponent for distance
  real(dp),dimension(1:MAXLEVEL)::a_refine = 1.0 ! Ellipticity (Y/X)
  real(dp),dimension(1:MAXLEVEL)::b_refine = 1.0 ! Ellipticity (Z/X)
  real(dp)::var_cut_refine=-1.0 ! Threshold for variable-based refinement
  real(dp)::mass_cut_refine=-1.0 ! Mass threshold for particle-based refinement
  integer::ivar_refine=-1 ! Variable index for refinement
  ! Fixed support remains the default for the opt-in zoom birth selector.
  logical::rar_adaptive_birth=.false.
#ifdef RAR_POPIII_L_MPI
  logical::rar_lmpi_header_ok=.false.,rar_lmpi_source_ok=.false.
#endif
  logical::rar_composite_birth=.false.
  ! Allow only tagged, massive gas cells to refine during cooling holdback.
  logical::rar_early_gas_refine=.false.
  integer::rar_birth_level=0
  real(dp)::rar_birth_cut=-1.0_dp
  ! Optional late-time disc refinement. Centre is fractional, sizes are proper.
  integer::rar_disc_level=0
  real(dp)::rar_disc_center(3)=-1._dp,rar_disc_normal(3)=0._dp
  real(dp)::rar_disc_radius_kpc=0._dp,rar_disc_halfheight_kpc=0._dp,rar_disc_start_a=0._dp
  logical::ic_refmap_fixed=.false. ! Keep the GRAFIC IC refinement region fixed
  logical::sink_refine=.false. ! Fully refine on sink particles
  logical::void_refine=.false. ! Enforce a mesh-level floor inside r_refine
  integer::void_refine_min_level=-1 ! Target minimum level inside the void region
  ! Void-only, environment-aware mesh floors.  This path is opt-in and leaves
  ! the standard RAMSES refinement calculation untouched when disabled.
  logical::void_web_refine=.false. ! Enable fixed-scale V-web refinement floors
  integer::void_web_env_level=-1   ! Velocity-shear level (-1 selects levelmin)
  integer::void_web_base_level=-1  ! Minimum level throughout the void scope
  integer::void_web_wall_level=-1  ! Minimum level in compressive web cells
  integer::void_web_hydro_max_level=-1 ! Highest level opened by scoped hydro triggers
  integer::void_web_scope_ivar=0   ! 0: IC refmap, -1: global, >0: passive scalar
  real(dp)::void_web_scope_cut=0.5d0 ! Passive-scalar mass-fraction threshold
  real(dp)::void_web_lambda_on=0.6d0 ! Compression threshold to enter wall state
  real(dp)::void_web_lambda_off=0.4d0 ! Lower threshold to leave wall state
  integer::void_web_update_interval=1 ! Coarse steps between V-web updates
  integer,allocatable,dimension(:)::void_web_state ! Bit 0: scope; bit 1: wall
  integer::void_web_state_step=-2147483647
  integer(i8b)::void_web_state_epoch=-1_i8b
  logical::void_web_state_valid=.false.
  real(dp),dimension(1:MAXLEVEL)::m_basic_refine=-1 ! Lagrangian threshold default ! (ONS)  
  real(dp)::m_refine_effective = 10000 ! (ONS)
  logical::q_refine_holdback=.true. !(ONS) ! default to the original form
  real(dp)::ref_fall_rate = 60.
  real(dp)::dr_proper=0.0d0           ! FPR target proper resolution [kpc]. 0=disabled.
  real(dp),dimension(1:MAXLEVEL)::m_refine_eff=-1.0  ! FPR-adjusted effective m_refine

  ! Initial condition files for each level
  logical::multiple=.false.
  character(LEN=80),dimension(1:MAXLEVEL)::initfile=' '
  character(LEN=20)::filetype='ascii'
  ! Maximum number of MPI ranks that may read the shared single-file GRAFIC
  ! fields concurrently.  Ranks are split into strided token chains at run
  ! time, so readers active at the same time are spread across the rank space.
  ! A non-positive value falls back to the legacy IOGROUPSIZE setting.
  integer::grafic_nreaders=4

  ! Initial condition regions parameters
  integer,parameter::MAXREGION=100
  integer                           ::nregion=0
  character(LEN=10),dimension(1:MAXREGION)::region_type='square'
  real(dp),dimension(1:MAXREGION)   ::x_center=0.
  real(dp),dimension(1:MAXREGION)   ::y_center=0.
  real(dp),dimension(1:MAXREGION)   ::z_center=0.
  real(dp),dimension(1:MAXREGION)   ::length_x=1.E10
  real(dp),dimension(1:MAXREGION)   ::length_y=1.E10
  real(dp),dimension(1:MAXREGION)   ::length_z=1.E10
  real(dp),dimension(1:MAXREGION)   ::exp_region=2.0

  ! Boundary conditions parameters
  integer,parameter::MAXBOUND=100
  logical                           ::simple_boundary=.false.
  integer                           ::nboundary=0
  integer                           ::icoarse_min=0
  integer                           ::icoarse_max=0
  integer                           ::jcoarse_min=0
  integer                           ::jcoarse_max=0
  integer                           ::kcoarse_min=0
  integer                           ::kcoarse_max=0
  integer ,dimension(1:MAXBOUND)    ::boundary_type=0
  integer ,dimension(1:MAXBOUND)    ::ibound_min=0
  integer ,dimension(1:MAXBOUND)    ::ibound_max=0
  integer ,dimension(1:MAXBOUND)    ::jbound_min=0
  integer ,dimension(1:MAXBOUND)    ::jbound_max=0
  integer ,dimension(1:MAXBOUND)    ::kbound_min=0
  integer ,dimension(1:MAXBOUND)    ::kbound_max=0
  logical                           ::no_inflow=.false.

  !Number of processes sharing one token
  !Only one process can write at a time in an I/O group
  integer::IOGROUPSIZE=0           ! Main snapshot
  integer::IOGROUPSIZEOUT=5           ! Main snapshot for output
  integer::IOGROUPSIZECONE=2       ! Lightcone
  integer::IOGROUPSIZEREP=0        ! Subfolder size
  logical::withoutmkdir=.false.    !If true mkdir should be done before the run
  logical::print_when_io=.true.   !If true print when IO
  logical::synchro_when_io=.true. !If true synchronize when IO

  ! Stochastic feedback:
  real(dp)::SN_dT2_min = 0d0        ! Temperature increase for stochastic SNe
  ! Velocity kick maximum for new stellar particles (in random direction)
  real(dp)::SF_kick_kms = -1d0
  ! Keep track of densities at which stellar particles are born and go SN:
  logical::write_stellar_densities=.false.
  ! Kimm feedback stuff:
  ! Efficiency of stellar feedback energy used to heat up/blow out the gas:
!  real(dp)::eff_sfbk=1.0D0
  real(dp)::E_SNII=1d51        ! different from ESN used in feedback.f90 
  integer ::loading_type = 0 ! 0: uniform, 1: turbulence-based
  ! Realistic time delay for individual star particle. t_delay is oldest age to consider if set:
  logical ::sn2_real_delay=.false.
  logical ::use_initial_mass=.false. ! read/write initial mass of particles
  real(dp) :: A_SN=3d5
  real(dp) :: expN_SN=-2d0/17d0
  real(dp) :: A_SN_geen = 5d5 
  real(dp) :: expN_SN_boost = -0.15    ! parameter needed to make sure 
  real(dp) :: expE_SN_boost = 16./17.  ! that pSN_geen = A_SN_Geen during an adiabatic phase
  real(dp) :: porosity = 1.0d0

  ! Star formation stuff:
  character(len=10)::star_maker='density' ! density,hopkins, cen, padoan
  real(dp)::T2thres_SF=1d10  ! Temperature threshold
  real(dp)::fstar_min=1d0     ! Mstar,min = nH*dx_min^3*fstar_min
  real(dp)::M_SNII=10d0       ! Mean progenitor mass of the TypeII SNe
  real(dp)::sf_lamjt=1d0      ! Number of cells below which the Jeans length trigger SF
  character(len=8 )::star_imf=''          ! salpeter,kroupa,(chabrier)
  ! Density above which SF will occur regardless of the kinematic condition (dark cloud):
  real(dp)::n_dc=1d10
  ! Density above which Hopkins and Cen SF routines are evaluated:
  real(dp)::n_gmc=1D-1
  ! Star particle mass in units of the number of SN:
  integer ::nsn2mass=-1

contains

  pure logical function rar_disc_valid()
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    rar_disc_valid=.false.
    if(.not.all(ieee_is_finite([rar_disc_center,rar_disc_normal,rar_disc_radius_kpc, &
         rar_disc_halfheight_kpc,rar_disc_start_a])))return
    if(rar_disc_level==0)then
       rar_disc_valid=all(rar_disc_center==-1._dp).and.all(rar_disc_normal==0._dp).and. &
            rar_disc_radius_kpc==0._dp.and.rar_disc_halfheight_kpc==0._dp.and.rar_disc_start_a==0._dp
       return
    endif
    if(ndim/=3.or..not.cosmo.or..not.hydro.or..not.poisson.or.simple_boundary.or.boxlen/=1._dp)return
    if(ic_refmap_fixed.or.void_refine.or.void_web_refine)return
    if(rar_disc_level<=levelmin.or.rar_disc_level>nlevelmax.or.nlevelmax>MAXLEVEL)return
    if(any(rar_disc_center<0._dp).or.any(rar_disc_center>=1._dp).or.any(abs(rar_disc_normal)>1._dp))return
    if(abs(sum(rar_disc_normal**2)-1._dp)>1.e-10_dp)return
    rar_disc_valid=rar_disc_radius_kpc>0._dp.and.rar_disc_halfheight_kpc>0._dp.and. &
         rar_disc_start_a>0._dp.and.rar_disc_start_a<=1._dp
  end function rar_disc_valid

  pure logical function rar_disc_intersects(pos,dx,box_kpc)
    implicit none
    real(dp),intent(in)::pos(3),dx,box_kpc
    real(dp)::r(3),axis(3),z,half,bound
    r=pos-rar_disc_center
    r=(r-anint(r))*box_kpc
    half=0.5_dp*dx*box_kpc
    bound=hypot(rar_disc_radius_kpc,rar_disc_halfheight_kpc)
    rar_disc_intersects=.false.
    if(any(abs(r)>bound+half))return
    ! At an image tie a tilted cylinder may intersect through another image.
    ! Keep ambiguous coarse cells until the next level can distinguish them.
    if(any(abs(r)+half>=box_kpc-bound))then
       rar_disc_intersects=.true.
       return
    endif
    axis=rar_disc_normal/sqrt(sum(rar_disc_normal**2))
    z=dot_product(axis,r)
    if(abs(z)>rar_disc_halfheight_kpc+half*sum(abs(axis)))return
    ! A cube projects within its circumsphere in the plane of the disc.
    rar_disc_intersects=sum((r-z*axis)**2)<=(rar_disc_radius_kpc+sqrt(3._dp)*half)**2
  end function rar_disc_intersects

  pure logical function rar_birth_map_valid()
    ! read_hydro_params sees the raw IC and mass arrays before the level shift.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: ninput,finest,parents
    real(dp) :: dm_mass
    if(rar_early_gas_refine)then
       rar_birth_map_valid=.false.
       if(.not.(rar_adaptive_birth.or.rar_composite_birth))return
       if(.not.cooling.or..not.q_refine_holdback.or.nlevel_collapse/=0)return
       if(void_refine.or.void_web_refine.or.any(r_refine>-1._dp))return
       ! The first parent gated by cooling is one level above the ICs.
       if(rar_birth_level<levelmin+count(initfile/=' ')+1)return
    endif
    if(rar_composite_birth)then
       ! Composite gas regrids on mass and the level tag in slot 18.
       ! A distinct final scalar carries the target fraction for births.
       rar_birth_map_valid=.false.
       if(rar_adaptive_birth.or.ic_refmap_fixed.or.ivar_refine/=0.or.filetype/='grafic'.or..not.poisson)return
       if(gpu_particle.or.gpu_poisson.or.gpu_fft.or.use_fdm.or.use_neutrino.or.sidm.or.use_bimond)return
       if(nrestart<0.or.(nrestart>0.and.informat/='hdf5'))return
       if(.not.all(ieee_is_finite([omega_b,omega_m,rar_birth_cut])))return
       if(omega_b<=0._dp.or.omega_m/=omega_b.or.rar_birth_cut/=0.5_dp)return
       parents=nlevelmax-levelmin
       ninput=count(initfile/=' ')
       if(levelmin<1.or.nlevelmax>MAXLEVEL.or.ninput<2.or.ninput>parents+1)return
       if(any(initfile(:ninput)==' ').or.rar_birth_level<levelmin+ninput-1)return
       if(.not.all(ieee_is_finite(m_refine(:parents))).or.any(m_refine(:parents)<=0._dp))return
       rar_birth_map_valid=.true.
       return
    endif
    rar_birth_map_valid=ic_refmap_fixed.and.ivar_refine==0
    if(.not.rar_adaptive_birth)return
    rar_birth_map_valid=.false.
    if(ic_refmap_fixed.or.ivar_refine/=18.or.filetype/='grafic'.or..not.poisson)return
    if(gpu_particle.or.gpu_poisson.or.gpu_fft.or.void_refine.or.void_web_refine)return
    if(use_fdm.or.use_neutrino.or.sidm.or.use_mond)return
    if(nrestart<0.or.(nrestart>0.and.informat/='hdf5'))return
    if(.not.all(ieee_is_finite([omega_b,omega_m,mass_cut_refine,var_cut_refine,rar_birth_cut])))return
    if(omega_b<=0._dp.or.omega_m<=omega_b)return
    if(var_cut_refine/=0.5_dp.or.rar_birth_cut<var_cut_refine)return
    parents=nlevelmax-levelmin
    ninput=count(initfile/=' ')
    if(levelmin<1.or.nlevelmax>MAXLEVEL.or.ninput<2.or.ninput>parents)return
    if(any(initfile(:ninput)==' '))return
    if(.not.all(ieee_is_finite(m_refine(:parents))))return
    if(any(m_refine(:parents)<=0._dp))return
    finest=levelmin+ninput-1
    if(rar_birth_level<finest)return
    dm_mass=(1._dp-omega_b/omega_m)*0.5_dp**(3*finest)
    if(dm_mass<=0._dp.or.mass_cut_refine<=dm_mass.or.mass_cut_refine>8._dp*dm_mass)return
    rar_birth_map_valid=.true.
  end function rar_birth_map_valid

  pure integer function rar_adaptive_restart_level(gas_mass,header_max) result(finest)
    ! Restart skips init_cosmo. Use the shifted GRAFIC paths and verify
    ! the level against the initial gas mass in the HDF5 header.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer,intent(in)::header_max
    real(dp),intent(in)::gas_mass
    integer::last
    real(dp)::expected
    finest=-1
    if(.not.rar_adaptive_birth.or.levelmin<1.or.nlevelmax>MAXLEVEL)return
    if(.not.all(ieee_is_finite([omega_b,omega_m,gas_mass])))return
    if(omega_b<=0._dp.or.omega_m<=omega_b.or.gas_mass<=0._dp)return
    last=levelmin-1+count(initfile(levelmin:nlevelmax)/=' ')
    if(last<=levelmin.or.last>header_max.or.last>rar_birth_level)return
    if(any(initfile(levelmin:last)==' '))return
    expected=(omega_b/omega_m)*0.5_dp**(ndim*last)
    if(abs(gas_mass-expected)>1.e-7_dp*expected)return
    finest=last
  end function rar_adaptive_restart_level

  pure logical function rar_birth_allowed(level,tracer,normalization)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer,intent(in)::level
    real(dp),intent(in)::tracer,normalization
    rar_birth_allowed=.false.
    if(level<rar_birth_level)return
    if(.not.ieee_is_finite(tracer).or..not.ieee_is_finite(normalization))return
    if(normalization<=0.0_dp)return
    rar_birth_allowed=tracer>rar_birth_cut*normalization
  end function rar_birth_allowed

  pure logical function rar_early_gas_cell(level,density,target,threshold)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer,intent(in)::level
    real(dp),intent(in)::density,target,threshold
    rar_early_gas_cell=.false.
    if(.not.rar_early_gas_refine.or.level>=rar_birth_level)return
    if(.not.ieee_is_finite(threshold))return
    if(threshold<=0._dp.or.density<threshold)return
    ! Test the same mass fraction as a birth at the requested level.
    rar_early_gas_cell=rar_birth_allowed(rar_birth_level,target,density)
  end function rar_early_gas_cell

  pure subroutine rar_seed_densities(scalars,old_density,new_density)
    ! Total metal is already primitive during sink creation. The eleven
    ! element densities and the zoom marker are still conservative.
    implicit none
    real(dp),intent(inout)::scalars(:)
    real(dp),intent(in)::old_density,new_density
    scalars=scalars*(new_density/old_density)
  end subroutine rar_seed_densities

  ! The output timetable belongs to the active namelist, not to the checkpoint
  ! from which a run happens to restart.  Find its first still-future entry so
  ! a seed produced with a shorter/different timetable cannot skip outputs.
  integer function restart_output_index(is_cosmological,nout,aout_values, &
       & tout_values,aexp_now,time_now)
    implicit none
    logical,intent(in)::is_cosmological
    integer,intent(in)::nout
    real(dp),intent(in)::aout_values(:),tout_values(:),aexp_now,time_now
    integer::i
    real(dp)::tolerance

    restart_output_index=max(1,nout)
    if(nout<=0)return
    tolerance=1d-12
    if(is_cosmological)then
       do i=1,nout
          if(aout_values(i)>aexp_now+max(tolerance,abs(aexp_now)*tolerance))then
             restart_output_index=i
             return
          end if
       end do
    else
       do i=1,nout
          if(tout_values(i)>time_now+max(tolerance,abs(time_now)*tolerance))then
             restart_output_index=i
             return
          end if
       end do
    end if
  end function restart_output_index

  integer function domain_sidm_pair_count(ndm)
    implicit none
    integer,intent(in)::ndm

    domain_sidm_pair_count=0
    if(sidm.and.ndm>=sidm_npart_min) &
         domain_sidm_pair_count=max(0,ndm)/2
  end function domain_sidm_pair_count

  ! Return the common load-balancing cost assigned to one leaf cell.
  !
  ! Grid weight describes an entire 2^ndim-cell AMR grid and is distributed
  ! over its children.  Particle and SIDM-pair weights are already counts for
  ! this actual leaf and must not be divided again.  Memory cost is independent
  ! of the AMR time-stepping hierarchy; work cost optionally includes niter.
  integer(kind=8) function domain_leaf_cost(npart,npair,niter,mesh_scale)
    implicit none
    integer,intent(in)::npart,npair
    integer(kind=8),intent(in)::niter
    real(dp),intent(in)::mesh_scale
    integer(kind=8)::grid_cost,part_cost,pair_cost
    real(dp)::scaled_grid

    if(memory_balance)then
       grid_cost=(int(max(0,mem_weight_grid),kind=8) + &
            int(twotondim-1,kind=8))/int(twotondim,kind=8)
       part_cost=int(max(0,mem_weight_part),kind=8)* &
            int(max(0,npart),kind=8)
       pair_cost=0_8
    else
       scaled_grid=dble(max(0,work_weight_grid))*max(0d0,mesh_scale)
       if(scaled_grid>dble(huge(grid_cost)))then
          grid_cost=huge(grid_cost)
       else
          grid_cost=ceiling(scaled_grid/dble(twotondim),kind=8)
       end if
       part_cost=int(max(0,work_weight_part),kind=8)* &
            int(max(0,npart),kind=8)
       pair_cost=int(max(0,work_weight_sidm_pair),kind=8)* &
            int(max(0,npair),kind=8)
    end if

    if(part_cost>huge(domain_leaf_cost)-grid_cost .or. &
         pair_cost>huge(domain_leaf_cost)-grid_cost-part_cost)then
       domain_leaf_cost=huge(domain_leaf_cost)
    else
       domain_leaf_cost=max(1_8,grid_cost+part_cost+pair_cost)
    end if
    if((.not.memory_balance).and.cost_weighting)then
       if(domain_leaf_cost>huge(domain_leaf_cost)/max(1_8,niter))then
          domain_leaf_cost=huge(domain_leaf_cost)
       else
          domain_leaf_cost=domain_leaf_cost*max(1_8,niter)
       end if
    end if
  end function domain_leaf_cost

  logical function work_remap_is_economic(imbalance,step_time,remap_time, &
       steps_since,predicted,required)
    implicit none
    real(dp),intent(in)::imbalance,step_time,remap_time
    integer,intent(in)::steps_since
    real(dp),intent(out),optional::predicted,required
    real(dp)::predicted_loc,required_loc,saving_fraction

    predicted_loc=0d0
    required_loc=0d0
    work_remap_is_economic=imbalance>remap_thresh .and. &
         steps_since>=lb_remap_min_interval
    if(work_remap_is_economic.and.step_time>0d0.and.remap_time>0d0)then
       saving_fraction=imbalance/(1d0+imbalance)
       predicted_loc=step_time*saving_fraction*dble(lb_remap_horizon)
       required_loc=lb_remap_safety*remap_time
       work_remap_is_economic=predicted_loc>=required_loc
    end if
    if(present(predicted))predicted=predicted_loc
    if(present(required))required=required_loc
  end function work_remap_is_economic

end module amr_parameters
