!################################################################
! CosmoLag-style multi-level composite wave FDM solver (fdm_kinetic=2)
!
! Evolves psi on all AMR levels simultaneously over a single global
! timestep with a volume-weighted symmetric 4th-order composite
! operator:
!   i hbar dpsi/dtau = (hbar^2 / 2) L psi + Phi psi,  L = v^-1 G^T w G
!
! Inside a level, G = (1, -27, 27, -1) / (24 h) is 4th order.
! Across coarse-fine borders, rows A/B/C and tangential quadratic
! interpolation preserve exactness for parabolas, linear flux, and
! linear volume quadrature, so L is strictly symmetric/Hermitian in
! the v-weighted inner product and conserves sum v |psi|^2 to roundoff.
!
! Kinetic drift exp(-i hbar L dtau / 2) is evaluated simultaneously
! across all levels by a Tal-Ezer & Kosloff (1984) Chebyshev expansion
! truncated below 1e-17, unconditionally stable for arbitrary dtau.
!
! Mesh topology uses distributed 8^3 blocks (4^3 octants of RAMSES 2^3
! grids) ordered by 64-bit Morton keys, with 27-neighbor proper-nesting
! closure and 4th-degree prolongation / cubic restriction on remeshing.
!################################################################
module fdm_fine_wave
  use amr_parameters, only: dp, i8b, MAXLEVEL, twotondim, ndim
  use iso_fortran_env, only: int64, int32
  implicit none
  private

  integer, parameter :: NB = 8
  integer, parameter :: NG = 2
  integer, parameter :: LO = -NG           ! -2
  integer, parameter :: HI = NB - 1 + NG   !  9
  integer, parameter :: NP = NB + 2*NG     ! 12
  integer, parameter :: NB3 = NB*NB*NB     ! 512
  integer, parameter :: NP3 = NP*NP*NP     ! 1728
  integer, parameter :: MAX_LEV = MAXLEVEL
  integer, parameter :: PATCH8 = 512
  integer, parameter :: ALL_DIRS = int(z'07ffffff')
  integer(int64), parameter :: KEY_INF = huge(1_int64)

  ! Row kinds along an axis
  integer, parameter :: R_NONE = 0, R_PLAIN = 1
  integer, parameter :: R_A0 = 2, R_A1 = 3
  integer, parameter :: R_B0 = 4, R_B1 = 5
  integer, parameter :: R_C0 = 6, R_C1 = 7

  ! Ghost exchange modes
  integer, parameter :: CM_F1 = 1, CM_E1 = 2, CM_A1 = 3, CM_A2 = 4, CM_F2 = 5
  integer, parameter :: CM_NMODE = 5
  integer, parameter :: mode_w(CM_NMODE) = [1, 1, 1, 2, 2]
  integer, parameter :: mode_kind(CM_NMODE) = [1, 2, 3, 3, 1]

  real(dp), parameter :: PI_DP = 3.1415926535897932384626433832795d0
  real(dp), parameter :: TWOPI_DP = 2.0d0 * PI_DP
  real(dp), parameter :: TOP_BOUND = 17.1d0
  integer, parameter :: CL_FDM_TRACE = 16
  integer, parameter :: CL_FDM_TRACE3 = CL_FDM_TRACE**3
  integer, parameter :: CL_FDM_ZOOM_MAX = 24
  real(dp), parameter :: ZOOM_REACH = 4.0d0
  integer, parameter :: ZOOM_CHUNK = 65536
  real(dp), parameter :: POIS_LEAST = 0.75d0
  real(dp), parameter :: POIS_MOST  = 1.37d0

  real(dp), parameter :: GAUSS_X(0:3) = [ &
       0.18343464249564980d0, 0.52553240991632899d0, 0.79666647741362674d0, 0.96028985649753623d0 ]
  real(dp), parameter :: GAUSS_W(0:3) = [ &
       0.36268378337836198d0, 0.31370664587788729d0, 0.22238103445337447d0, 0.10122853629037626d0 ]
  real(dp), parameter :: FLUID_VAL4(0:3) = [ &
       -665.0d0/10368.0d0, 2261.0d0/3456.0d0, 1615.0d0/3456.0d0, -595.0d0/10368.0d0 ]
  real(dp), parameter :: FLUID_SLOPE4(0:3) = [ &
       -1.0d0/288.0d0, -103.0d0/96.0d0, 37.0d0/32.0d0, -23.0d0/288.0d0 ]
  real(dp), parameter :: FLUID_TINY = 1.0d-30
  real(dp), parameter :: FLUID_FLOOR_REL = 1.0d-12
  integer, parameter :: CROSS_NT = 8

  ! Deconvolution / widening 5-pt symmetric stencil filters (CosmoLag cl_ngr_mesh.c / cl_fdm_fine.c)
  real(dp), parameter :: CM_NARROW(0:2) = [1.0d0,  5.0d0/32.0d0,   55.0d0/2048.0d0]
  real(dp), parameter :: CM_SHARP(0:2)  = [1.0d0,  5.0d0/24.0d0,   47.0d0/1152.0d0]
  real(dp), parameter :: CM_WIDEN(0:2)  = [1.0d0, -5.0d0/32.0d0,   -5.0d0/2048.0d0]

  ! Exact CosmoLag row coefficients for w G * 24 and row weights row_w
  real(dp), parameter :: ROW_C(0:5, 0:7) = reshape([ &
       0.0d0,          0.0d0,             0.0d0,             0.0d0,            0.0d0,         0.0d0, & ! R_NONE
       0.0d0,          1.0d0,           -27.0d0,            27.0d0,           -1.0d0,         0.0d0, & ! R_PLAIN
       0.0d0,    32.0d0/33.0d0, -12281.0d0/462.0d0, 12295.0d0/462.0d0,        -1.0d0,         0.0d0, & ! R_A0
       0.0d0,          1.0d0,   -12295.0d0/462.0d0, 12281.0d0/462.0d0, -32.0d0/33.0d0,        0.0d0, & ! R_A1
       0.0d0,   -10.0d0/77.0d0,  -8854.0d0/385.0d0,  1252.0d0/55.0d0,    4.0d0/11.0d0,        0.0d0, & ! R_B0
       0.0d0,    -4.0d0/11.0d0,  -1252.0d0/55.0d0,  8854.0d0/385.0d0,   10.0d0/77.0d0,        0.0d0, & ! R_B1
   49.0d0/66.0d0, -853.0d0/330.0d0, -3841.0d0/165.0d0, 862.0d0/33.0d0,        -1.0d0,         0.0d0, & ! R_C0
       0.0d0,          1.0d0,    -862.0d0/33.0d0,  3841.0d0/165.0d0,   853.0d0/330.0d0, -49.0d0/66.0d0 & ! R_C1
       ], [6, 8])

  real(dp), parameter :: ROW_W(0:7) = [ &
       0.0d0, 1.0d0, 336.0d0/331.0d0, 336.0d0/331.0d0, &
       70.0d0/103.0d0, 70.0d0/103.0d0, 120.0d0/127.0d0, 120.0d0/127.0d0 ]

  ! Tangential quadratic border interpolation (row3)
  real(dp), parameter :: ROW3(0:2, 0:1) = reshape([ &
       5.0d0/32.0d0, 15.0d0/16.0d0, -3.0d0/32.0d0, &
      -3.0d0/32.0d0, 15.0d0/16.0d0,  5.0d0/32.0d0 ], [3, 2])

  ! 4th-degree cell-center prolongation (row5) and side rows (side5) for ghost centres
  real(dp), parameter :: ROW5(0:4, 0:1) = reshape([ &
       -45.0d0/2048.0d0, 105.0d0/512.0d0, 945.0d0/1024.0d0, -63.0d0/512.0d0,  35.0d0/2048.0d0, &
        35.0d0/2048.0d0, -63.0d0/512.0d0, 945.0d0/1024.0d0, 105.0d0/512.0d0, -45.0d0/2048.0d0 ], [5, 2])
  real(dp), parameter :: SIDE5(0:4, 0:1, 0:1) = reshape([ &
       195.0d0/2048.0d0,  585.0d0/512.0d0, -351.0d0/1024.0d0,  65.0d0/512.0d0, -45.0d0/2048.0d0, &
       -77.0d0/2048.0d0,  385.0d0/512.0d0,  385.0d0/1024.0d0, -55.0d0/512.0d0,  35.0d0/2048.0d0, &
        35.0d0/2048.0d0,  -55.0d0/512.0d0,  385.0d0/1024.0d0, 385.0d0/512.0d0, -77.0d0/2048.0d0, &
       -45.0d0/2048.0d0,   65.0d0/512.0d0, -351.0d0/1024.0d0, 585.0d0/512.0d0, 195.0d0/2048.0d0 ], [5, 2, 2])

  ! Cubic cell-center restriction (centre_block)
  real(dp), parameter :: CTR_SIDE0(0:3) = [ 5.0d0/16.0d0, 15.0d0/16.0d0, -5.0d0/16.0d0,  1.0d0/16.0d0]
  real(dp), parameter :: CTR_MID(0:3)   = [-1.0d0/16.0d0,  9.0d0/16.0d0,  9.0d0/16.0d0, -1.0d0/16.0d0]
  real(dp), parameter :: CTR_SIDE1(0:3) = [ 1.0d0/16.0d0, -5.0d0/16.0d0, 15.0d0/16.0d0,  5.0d0/16.0d0]

  integer, parameter :: STEP_D(0:2) = [1, 3, 9]

  ! ----------------------------------------------------------------
  ! Data structures
  ! ----------------------------------------------------------------
  type :: mesh_link_t
     integer :: n = 0
     integer, allocatable :: rank(:)
     integer, allocatable :: s0(:), r0(:)
     integer, allocatable :: sb(:), rb(:)
     integer, allocatable :: sd(:), rd(:)
     integer, allocatable :: so(:,:), ro(:,:)   ! (0:nrec, CM_NMODE)
  end type mesh_link_t

  type :: border_block_t
     integer :: kind(0:NB, 0:3, 0:2) = 0              ! (n, q, axis)
     real(dp) :: w(0:NB, 0:NB-1, 0:NB-1, 0:2) = 0.0d0 ! (n, u, v, axis)
     real(dp) :: v(0:NB-1, 0:NB-1, 0:NB-1) = 1.0d0    ! (i, j, k)
  end type border_block_t

  type :: ramses_map_t
     integer :: nsend = 0, nrecv = 0
     integer, allocatable :: scount(:), rcount(:), sdispl(:), rdispl(:)
     integer, allocatable :: r_cell(:)           ! local RAMSES cell indices (1:nsend)
     integer, allocatable :: b_idx(:)            ! block index (1:nrecv)
     integer, allocatable :: b_ix(:), b_iy(:), b_iz(:) ! 0..7 cell coords (1:nrecv)
     integer, allocatable :: leaf_cell(:)        ! local RAMSES leaf cell indices (1:nleaf_send)
     integer :: nleaf_send = 0, nleaf_recv = 0
     integer, allocatable :: l_scount(:), l_rcount(:), l_sdispl(:), l_rdispl(:)
     integer, allocatable :: l_bidx(:), l_bix(:), l_biy(:), l_biz(:)
  end type ramses_map_t

  type :: fine_level_t
     integer :: n = 0, bps = 0, nb = 0
     integer(int64) :: nb_all = 0_int64
     real(dp) :: h = 0.0d0
     integer(int64), allocatable :: key(:)       ! (nb)
     integer(int64), allocatable :: cut(:)       ! (0:nranks)
     integer(int64), allocatable :: cv(:)        ! (nb) 64-bit covered-octant mask
     integer, allocatable :: nbr(:,:)            ! (0:26, nb)
     integer, allocatable :: par(:)              ! (nb)
     logical, allocatable :: open(:)             ! (nb)
     integer :: n_open = 0
     type(mesh_link_t) :: gh, pl
     type(ramses_map_t) :: rmap
     real(dp), allocatable :: psi_re(:,:,:,:)    ! (LO:HI, LO:HI, LO:HI, nb)
     real(dp), allocatable :: psi_im(:,:,:,:)    ! (LO:HI, LO:HI, LO:HI, nb)
     real(dp), allocatable :: phi(:,:,:,:)       ! (LO:HI, LO:HI, LO:HI, nb)
     integer, allocatable :: at(:)               ! (nb) border block index, or 0
     type(border_block_t), allocatable :: bb(:)  ! (nbb)
     type(border_block_t), allocatable :: closed(:) ! (nbb) wave-closed border blocks on finest fluid level
     integer :: nbb = 0
  end type fine_level_t

  type :: fine_mesh_t
     logical :: initialized = .false.
     logical :: is_standalone_test = .false.
     integer :: comm = 0
     integer :: me = 0, nrank = 1
     integer :: mg_low = 1, base = 1, top = 1, first_wave = 1
     real(dp) :: boxlen_eff = 1.0d0
     real(dp) :: last_dtau = 0.0d0
     real(dp) :: mean_mass = 0.0d0
     real(dp) :: fluid_added = 0.0d0
     logical :: started = .false.
     integer :: turns(3) = 0
     logical, allocatable :: near(:)             ! finest fluid level blocks touched by wave operator
     integer :: n_zoom = 0
     real(dp), allocatable :: trace(:,:)         ! (6, n_zoom * CL_FDM_TRACE^3)
     real(dp) :: zoom_box(3, 2, CL_FDM_ZOOM_MAX) = 0.0d0
     integer(i8b) :: cached_epoch = -1_i8b
     integer :: cached_ngrid(MAX_LEV) = -1
     integer :: cached_first_igrid(MAX_LEV) = -1
     type(fine_level_t) :: lev(MAX_LEV)
     real(dp), allocatable :: sbuf(:), rbuf(:)
  end type fine_mesh_t

  type :: level_pad_t
     real(dp), allocatable :: a(:,:,:,:)         ! (LO:HI, LO:HI, LO:HI, nb)
  end type level_pad_t

  type :: level_cell_t
     real(dp), allocatable :: a(:,:,:,:)         ! (0:NB-1, 0:NB-1, 0:NB-1, nb)
  end type level_cell_t

  type :: level_z5_t
     real(dp), allocatable :: a(:,:,:,:,:)       ! (0:NB-1, 0:NB-1, 0:NB-1, 5, nb)
  end type level_z5_t

  type :: level_z4_t
     real(dp), allocatable :: a(:,:,:,:,:)       ! (0:NB-1, 0:NB-1, 0:NB-1, 4, nb)
  end type level_z4_t

  type :: block_snap_t
     integer :: nb = 0
     integer(int64), allocatable :: key(:)
     real(dp), allocatable :: re(:,:,:,:)        ! (0:NB-1, 0:NB-1, 0:NB-1, nb)
     real(dp), allocatable :: im(:,:,:,:)        ! (0:NB-1, 0:NB-1, 0:NB-1, nb)
  end type block_snap_t

  type :: keys_list_t
     integer :: n = 0
     integer(int64), allocatable :: k(:)
  end type keys_list_t

  type :: crossing_t
     integer :: n = 0, terms = 0
     integer, allocatable :: r_lv(:), r_b(:), r_a(:), r_n(:), r_q(:)
     real(dp), allocatable :: term(:,:,:,:,:)   ! (0:15, 0:1, 0:terms-1, 0:1, n)
     real(dp), allocatable :: bj(:,:)           ! (0:terms-1, 0:CROSS_NT-1)
     real(dp) :: r_t(0:CROSS_NT-1) = 0.0d0
     integer :: used(0:CROSS_NT-1) = 0
     logical :: has_edges = .false.
     real(dp), allocatable :: covered(:,:,:,:)  ! (LO:HI, LO:HI, LO:HI, nbb_low)
     real(dp), allocatable :: part_c(:,:,:,:), part_f(:,:,:,:)
  end type crossing_t

  type :: fdm_zoom_ic_t
     logical :: active = .false.
     integer :: n_lev = 0
     integer :: patch_all(CL_FDM_ZOOM_MAX) = 0
     integer :: patch_n(3, CL_FDM_ZOOM_MAX) = 0
     real(dp) :: patch_lo(3, CL_FDM_ZOOM_MAX) = 0.0d0
     integer :: patch_keep(2, 3, CL_FDM_ZOOM_MAX) = 0
     real(dp) :: patch_wide(CL_FDM_ZOOM_MAX) = 1.0d0
     integer :: n_pt = 0
     real(dp), allocatable :: pt_x(:,:)          ! (3, n_pt) code coords (unwrapped)
     real(dp), allocatable :: pt_u(:,:)          ! (3, n_pt) code velocity
     real(dp), allocatable :: pt_w(:)            ! (n_pt) blend weight
     integer, allocatable :: pt_lev(:)           ! (n_pt) 0..n_lev-1 (ordered by level)
     real(dp), allocatable :: raw_trace(:,:,:)   ! (6, CL_FDM_TRACE3, n_lev)
     logical :: have_speed = .false.
     type(level_cell_t) :: zoom_speed(MAX_LEV)
  end type fdm_zoom_ic_t

  type :: fdm_nuc_patch_t
     integer :: nx = 0, ny = 0, nz = 0
     real(dp) :: x0(3) = 0.0d0, dx = 0.0d0
     real(dp), allocatable :: re(:,:,:), im(:,:,:)
  end type fdm_nuc_patch_t

  type :: fdm_nuc_ic_t
     logical :: active = .false.
     integer :: n_patches = 0
     real(dp) :: boxlen_file = 0.0d0
     type(fdm_nuc_patch_t), allocatable :: p(:)
  end type fdm_nuc_ic_t

  type(fine_mesh_t), save :: g_mesh
  type(fdm_zoom_ic_t), save :: g_zoom_ic
  type(fdm_nuc_ic_t), save :: g_nuc_ic
  logical, save :: g_ledger_header_done = .false.
  logical, save :: g_ledger_step0_done = .false.
  logical, save :: g_step_valid = .false.
  logical, save :: g_step_have_ws = .false.
  integer(i8b), save :: g_step_topover = -1_i8b
  real(dp), save :: g_step_aexp = 1.0d0
  real(dp), save :: g_step_s_open = 1.0d0
  real(dp), save :: g_w_ramp = 0.0d0
  real(dp), save :: g_epot_ww = 0.0d0
  real(dp), save :: g_v_bhw = 0.0d0
  real(dp), save :: g_epot_bhw = 0.0d0
  real(dp), save :: g_epot_bhbh = 0.0d0
  real(dp), allocatable, save :: g_step_ws(:,:), g_step_wo(:,:)
  type(block_snap_t), save :: g_snap(MAX_LEV)
  real(dp), save :: g_remesh_mass_before = 0.0d0
  logical, save :: g_have_snap = .false.
  logical, save :: g_have_base_init = .false.
  real(dp), allocatable, save :: g_base_amp(:,:,:,:)
  real(dp), allocatable, save :: g_base_theta(:,:,:,:)
  type(keys_list_t), save :: g_pending_oct(MAX_LEV)
  logical, save :: g_has_pending_oct(MAX_LEV) = .false.

  ! Public API for RAMSES hooks
  public :: fdm_fine_free
  public :: fdm_fine_rebuild_from_ramses
  public :: fdm_fine_sync_from_ramses
  public :: fdm_fine_sync_to_ramses
  public :: fdm_fine_sync_phi_from_ramses
  public :: fdm_fine_mass
  public :: fdm_fine_totals
  public :: fdm_fine_dt
  public :: fdm_fine_kick
  public :: fdm_fine_drift
  public :: fdm_fine_open_step
  public :: fdm_fine_close_step
  public :: fdm_fine_sync_and_close_output
  public :: fdm_fine_flag_level
  public :: fdm_fine_close_level_flags
  public :: fdm_fine_clear_pending_flags
  public :: fdm_fine_pre_remesh
  public :: fdm_fine_post_remesh
  public :: fdm_fine_store_base_amp_theta
  public :: fdm_fine_store_base_amp_theta_cell
  public :: fdm_fine_clear_base_amp_theta
  public :: fdm_fine_apply_base_amp_theta
  public :: fdm_fine_audit_operator
  public :: fdm_fine_diagnostics
  public :: fdm_fine_init_from_ramses
  public :: fdm_fine_compute_forces
  public :: fdm_fine_write_state
  public :: fdm_fine_read_state
  public :: fdm_zoom_load_grafic
  public :: fdm_zoom_apply_state
  public :: fdm_zoom_check_speed
  public :: fdm_zoom_free_ic
  public :: fdm_zoom_is_active
  public :: fdm_nuclear_load_ic
  public :: fdm_nuclear_apply_to_ramses
  public :: fdm_nuclear_free_ic
  public :: fdm_nuclear_is_active
  public :: fdm_skip_ramses_poisson
  public :: fdm_skip_ramses_sink_clouds

  ! Public low-level API for standalone exact unit/convergence tests
  public :: fdm_fine_test_build_patch
  public :: fdm_fine_test_get_info
  public :: fdm_fine_test_set_cell
  public :: fdm_fine_test_get_cell
  public :: fdm_fine_test_get_phi
  public :: fdm_fine_test_apply_l
  public :: fdm_fine_test_drift
  public :: fdm_fine_test_audit
  public :: fdm_fine_test_mass
  public :: fdm_fine_test_remesh_like
  public :: fdm_fine_test_poisson
  public :: fdm_fine_test_point_gravity
  public :: fdm_fine_test_build_fluid_patch
  public :: fdm_fine_test_set_turns
  public :: fdm_fine_test_set_mean
  public :: fdm_fine_test_fluid_dt
  public :: fdm_fine_test_fluid_energy
  public :: fdm_fine_test_fluid_too_fast
  public :: fdm_fine_test_totals
  public :: fdm_fine_test_fluid_added
  public :: fdm_fine_test_kick
  public :: fdm_fine_test_momentum
  public :: fdm_fine_test_dt_courant
  public :: fdm_fine_test_build_hole_mesh

contains

  ! ================================================================
  ! Morton key helpers (64-bit, up to 21 bits per axis -> level <= 24)
  ! ================================================================
  pure function spread_bits(v_in) result(res)
    integer, intent(in) :: v_in
    integer(int64) :: res, v
    v = iand(int(v_in, int64), int(z'001fffff', int64))
    v = iand(ior(v, ishft(v, 32)), int(z'001f00000000ffff', int64))
    v = iand(ior(v, ishft(v, 16)), int(z'001f0000ff0000ff', int64))
    v = iand(ior(v, ishft(v,  8)), int(z'100f00f00f00f00f', int64))
    v = iand(ior(v, ishft(v,  4)), int(z'10c30c30c30c30c3', int64))
    v = iand(ior(v, ishft(v,  2)), int(z'1249249249249249', int64))
    res = v
  end function spread_bits

  pure function compact_bits(v_in) result(res)
    integer(int64), intent(in) :: v_in
    integer :: res
    integer(int64) :: v
    v = iand(v_in, int(z'1249249249249249', int64))
    v = iand(ior(v, ishft(v, -2)), int(z'10c30c30c30c30c3', int64))
    v = iand(ior(v, ishft(v, -4)), int(z'100f00f00f00f00f', int64))
    v = iand(ior(v, ishft(v, -8)), int(z'001f0000ff0000ff', int64))
    v = iand(ior(v, ishft(v,-16)), int(z'001f00000000ffff', int64))
    v = iand(ior(v, ishft(v,-32)), int(z'001fffff', int64))
    res = int(v)
  end function compact_bits

  pure function cm_key(ix, iy, iz) result(k)
    integer, intent(in) :: ix, iy, iz
    integer(int64) :: k
    k = ior(ior(spread_bits(ix), ishft(spread_bits(iy), 1)), ishft(spread_bits(iz), 2))
  end function cm_key

  pure subroutine cm_key_xyz(k, xyz)
    integer(int64), intent(in) :: k
    integer, intent(out) :: xyz(3)
    xyz(1) = compact_bits(k)
    xyz(2) = compact_bits(ishft(k, -1))
    xyz(3) = compact_bits(ishft(k, -2))
  end subroutine cm_key_xyz

  pure function cm_oct_bit(ox, oy, oz) result(bpos)
    integer, intent(in) :: ox, oy, oz
    integer :: bpos
    bpos = (ox + 1) + 4*(oy + 1) + 16*(oz + 1)
  end function cm_oct_bit

  pure function cm_covered(cv, i, j, k) result(is_cov)
    integer(int64), intent(in) :: cv
    integer, intent(in) :: i, j, k
    logical :: is_cov
    integer :: bpos
    bpos = ishft(i + 4, -2) + 4*ishft(j + 4, -2) + 16*ishft(k + 4, -2)
    is_cov = btest(cv, bpos)
  end function cm_covered

  pure function is_leaf_cell(cv, i, j, k) result(ok)
    integer(int64), intent(in) :: cv
    integer, intent(in) :: i, j, k
    logical :: ok
    ok = .not. cm_covered(cv, i, j, k)
  end function is_leaf_cell

  pure function first_of(n_all, nrank, r) result(idx)
    integer(int64), intent(in) :: n_all
    integer, intent(in) :: nrank, r
    integer(int64) :: idx
    idx = (n_all * int(r, int64) + int(nrank - 1, int64)) / int(nrank, int64)
  end function first_of

  pure function find_key(keys, n, k) result(pos)
    integer, intent(in) :: n
    integer(int64), intent(in) :: keys(n), k
    integer :: pos, lo_i, hi_i, mid
    lo_i = 1
    hi_i = n + 1
    do while (lo_i < hi_i)
       mid = lo_i + (hi_i - lo_i) / 2
       if (keys(mid) < k) then
          lo_i = mid + 1
       else
          hi_i = mid
       end if
    end do
    if (lo_i <= n) then
       if (keys(lo_i) == k) then
          pos = lo_i
          return
       end if
    end if
    pos = -1
  end function find_key

  pure function owner_of(cut, nrank, k) result(rk)
    integer, intent(in) :: nrank
    integer(int64), intent(in) :: cut(0:nrank), k
    integer :: rk, lo_r, hi_r, mid
    lo_r = 0
    hi_r = nrank
    do while (hi_r - lo_r > 1)
       mid = (lo_r + hi_r) / 2
       if (cut(mid) <= k) then
          lo_r = mid
       else
          hi_r = mid
       end if
    end do
    rk = lo_r
  end function owner_of

  pure subroutine dir_xyz(d, c)
    integer, intent(in) :: d
    integer, intent(out) :: c(3)
    c(1) = modulo(d, 3) - 1
    c(2) = modulo(d / 3, 3) - 1
    c(3) = d / 9 - 1
  end subroutine dir_xyz

  pure function dir_kind(d) result(t)
    integer, intent(in) :: d
    integer :: t
    t = 0
    if (modulo(d, 3) /= 1) t = t + 1
    if (modulo(d / 3, 3) /= 1) t = t + 1
    if (d / 9 /= 1) t = t + 1
  end function dir_kind

  pure function region_len(d, mode) result(rlen)
    integer, intent(in) :: d, mode
    integer :: rlen, t, w
    t = dir_kind(d)
    w = mode_w(mode)
    if (t > mode_kind(mode) .or. t == 0) then
       rlen = 0
    else if (t == 1) then
       rlen = w * NB * NB
    else if (t == 2) then
       rlen = w * w * NB
    else
       rlen = w * w * w
    end if
  end function region_len

  pure subroutine region_box(d, w, lo_b, len_b, sh_b)
    integer, intent(in) :: d, w
    integer, intent(out) :: lo_b(3), len_b(3), sh_b(3)
    integer :: c(3), a
    call dir_xyz(d, c)
    do a = 1, 3
       if (c(a) < 0) then
          lo_b(a) = -w
          len_b(a) = w
       else if (c(a) > 0) then
          lo_b(a) = NB
          len_b(a) = w
       else
          lo_b(a) = 0
          len_b(a) = NB
       end if
       sh_b(a) = -NB * c(a)
    end do
  end subroutine region_box

  ! ================================================================
  ! Sorting helpers (iterative mergesort for int64 & link records)
  ! ================================================================
  subroutine sort_unique_i64(arr, n_in, n_out)
    integer(int64), allocatable, intent(inout) :: arr(:)
    integer, intent(in) :: n_in
    integer, intent(out) :: n_out
    integer(int64), allocatable :: tmp(:)
    integer :: i, n_orig
    n_orig = n_in
    if (n_orig <= 0) then
       n_out = 0
       return
    end if
    if (n_orig > 1) then
       allocate(tmp(n_orig))
       call msort_i64(arr, tmp, 1, n_orig)
       deallocate(tmp)
    end if
    n_out = 1
    do i = 2, n_orig
       if (arr(i) /= arr(n_out)) then
          n_out = n_out + 1
          arr(n_out) = arr(i)
       end if
    end do
  end subroutine sort_unique_i64

  recursive subroutine msort_i64(a, tmp, l, r)
    integer(int64), intent(inout) :: a(:), tmp(:)
    integer, intent(in) :: l, r
    integer :: m, i, j, k
    integer(int64) :: v
    if (r - l <= 24) then
       do i = l + 1, r
          v = a(i)
          j = i - 1
          do while (j >= l)
             if (a(j) <= v) exit
             a(j + 1) = a(j)
             j = j - 1
          end do
          a(j + 1) = v
       end do
       return
    end if
    m = (l + r) / 2
    call msort_i64(a, tmp, l, m)
    call msort_i64(a, tmp, m + 1, r)
    if (a(m) <= a(m + 1)) return
    i = l; j = m + 1; k = l
    do while (i <= m .and. j <= r)
       if (a(i) <= a(j)) then
          tmp(k) = a(i); i = i + 1
       else
          tmp(k) = a(j); j = j + 1
       end if
       k = k + 1
    end do
    do while (i <= m)
       tmp(k) = a(i); i = i + 1; k = k + 1
    end do
    do while (j <= r)
       tmp(k) = a(j); j = j + 1; k = k + 1
    end do
    a(l:r) = tmp(l:r)
  end subroutine msort_i64

  pure logical function link_less(r1, k1, d1, r2, k2, d2)
    integer, intent(in) :: r1, d1, r2, d2
    integer(int64), intent(in) :: k1, k2
    if (r1 /= r2) then
       link_less = (r1 < r2)
    else if (k1 /= k2) then
       link_less = (k1 < k2)
    else
       link_less = (d1 < d2)
    end if
  end function link_less

  recursive subroutine msort_links(rk, ky, dr, bk, trk, tky, tdr, tbk, l, r)
    integer, intent(inout) :: rk(:), dr(:), bk(:), trk(:), tdr(:), tbk(:)
    integer(int64), intent(inout) :: ky(:), tky(:)
    integer, intent(in) :: l, r
    integer :: m, i, j, k, vr, vd, vb
    integer(int64) :: vk
    if (r - l <= 24) then
       do i = l + 1, r
          vr = rk(i); vk = ky(i); vd = dr(i); vb = bk(i)
          j = i - 1
          do while (j >= l)
             if (.not. link_less(vr, vk, vd, rk(j), ky(j), dr(j))) exit
             rk(j + 1) = rk(j); ky(j + 1) = ky(j); dr(j + 1) = dr(j); bk(j + 1) = bk(j)
             j = j - 1
          end do
          rk(j + 1) = vr; ky(j + 1) = vk; dr(j + 1) = vd; bk(j + 1) = vb
       end do
       return
    end if
    m = (l + r) / 2
    call msort_links(rk, ky, dr, bk, trk, tky, tdr, tbk, l, m)
    call msort_links(rk, ky, dr, bk, trk, tky, tdr, tbk, m + 1, r)
    i = l; j = m + 1; k = l
    do while (i <= m .and. j <= r)
       if (.not. link_less(rk(j), ky(j), dr(j), rk(i), ky(i), dr(i))) then
          trk(k) = rk(i); tky(k) = ky(i); tdr(k) = dr(i); tbk(k) = bk(i); i = i + 1
       else
          trk(k) = rk(j); tky(k) = ky(j); tdr(k) = dr(j); tbk(k) = bk(j); j = j + 1
       end if
       k = k + 1
    end do
    do while (i <= m)
       trk(k) = rk(i); tky(k) = ky(i); tdr(k) = dr(i); tbk(k) = bk(i); i = i + 1; k = k + 1
    end do
    do while (j <= r)
       trk(k) = rk(j); tky(k) = ky(j); tdr(k) = dr(j); tbk(k) = bk(j); j = j + 1; k = k + 1
    end do
    rk(l:r) = trk(l:r); ky(l:r) = tky(l:r); dr(l:r) = tdr(l:r); bk(l:r) = tbk(l:r)
  end subroutine msort_links

  subroutine route_i64(M, send_val, send_dst, ns, recv_val, nr)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    integer(int64), intent(in) :: send_val(:)
    integer, intent(in) :: send_dst(:)
    integer, intent(in) :: ns
    integer(int64), allocatable, intent(out) :: recv_val(:)
    integer, intent(out) :: nr
    integer, allocatable :: scount(:), rcount(:), sdispl(:), rdispl(:), pos(:)
    integer(int64), allocatable :: sbuf(:)
    integer :: i, r, info

    if (M%nrank == 1) then
       nr = ns
       allocate(recv_val(max(nr, 1)))
       if (ns > 0) recv_val(1:ns) = send_val(1:ns)
       return
    end if
#ifndef WITHOUTMPI
    allocate(scount(0:M%nrank-1), rcount(0:M%nrank-1))
    allocate(sdispl(0:M%nrank-1), rdispl(0:M%nrank-1), pos(0:M%nrank-1))
    scount = 0
    do i = 1, ns
       scount(send_dst(i)) = scount(send_dst(i)) + 1
    end do
    sdispl(0) = 0
    do r = 1, M%nrank - 1
       sdispl(r) = sdispl(r - 1) + scount(r - 1)
    end do
    pos = sdispl
    allocate(sbuf(max(ns, 1)))
    do i = 1, ns
       r = send_dst(i)
       pos(r) = pos(r) + 1
       sbuf(pos(r)) = send_val(i)
    end do
    call MPI_ALLTOALL(scount, 1, MPI_INTEGER, rcount, 1, MPI_INTEGER, M%comm, info)
    rdispl(0) = 0
    do r = 1, M%nrank - 1
       rdispl(r) = rdispl(r - 1) + rcount(r - 1)
    end do
    nr = rdispl(M%nrank - 1) + rcount(M%nrank - 1)
    allocate(recv_val(max(nr, 1)))
    call MPI_ALLTOALLV(sbuf, scount, sdispl, MPI_INTEGER8, &
         recv_val, rcount, rdispl, MPI_INTEGER8, M%comm, info)
    deallocate(scount, rcount, sdispl, rdispl, pos, sbuf)
#else
    nr = ns
    allocate(recv_val(max(nr, 1)))
    if (ns > 0) recv_val(1:ns) = send_val(1:ns)
#endif
  end subroutine route_i64

  subroutine route_records_dp(M, send_key, send_data, send_dst, ns, ncols, recv_key, recv_data, nr)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    integer(int64), intent(in) :: send_key(:)
    real(dp), intent(in) :: send_data(:,:)   ! (ncols, max(ns,1))
    integer, intent(in) :: send_dst(:)
    integer, intent(in) :: ns, ncols
    integer(int64), allocatable, intent(out) :: recv_key(:)
    real(dp), allocatable, intent(out) :: recv_data(:,:)
    integer, intent(out) :: nr
    integer, allocatable :: scount(:), rcount(:), sdispl(:), rdispl(:), pos(:)
    integer, allocatable :: sc2(:), rc2(:), sd2(:), rd2(:)
    integer(int64), allocatable :: skbuf(:)
    real(dp), allocatable :: sdbuf(:,:)
    integer :: i, r, p, info

    if (M%nrank == 1) then
       nr = ns
       allocate(recv_key(max(nr, 1)), recv_data(ncols, max(nr, 1)))
       if (ns > 0) then
          recv_key(1:ns) = send_key(1:ns)
          recv_data(:, 1:ns) = send_data(:, 1:ns)
       end if
       return
    end if
#ifndef WITHOUTMPI
    allocate(scount(0:M%nrank-1), rcount(0:M%nrank-1))
    allocate(sdispl(0:M%nrank-1), rdispl(0:M%nrank-1), pos(0:M%nrank-1))
    scount = 0
    do i = 1, ns
       scount(send_dst(i)) = scount(send_dst(i)) + 1
    end do
    sdispl(0) = 0
    do r = 1, M%nrank - 1
       sdispl(r) = sdispl(r - 1) + scount(r - 1)
    end do
    pos = sdispl
    allocate(skbuf(max(ns, 1)), sdbuf(ncols, max(ns, 1)))
    do i = 1, ns
       r = send_dst(i)
       pos(r) = pos(r) + 1
       p = pos(r)
       skbuf(p) = send_key(i)
       sdbuf(:, p) = send_data(:, i)
    end do
    call MPI_ALLTOALL(scount, 1, MPI_INTEGER, rcount, 1, MPI_INTEGER, M%comm, info)
    rdispl(0) = 0
    do r = 1, M%nrank - 1
       rdispl(r) = rdispl(r - 1) + rcount(r - 1)
    end do
    nr = rdispl(M%nrank - 1) + rcount(M%nrank - 1)
    allocate(recv_key(max(nr, 1)), recv_data(ncols, max(nr, 1)))
    call MPI_ALLTOALLV(skbuf, scount, sdispl, MPI_INTEGER8, &
         recv_key, rcount, rdispl, MPI_INTEGER8, M%comm, info)
    allocate(sc2(0:M%nrank-1), rc2(0:M%nrank-1), sd2(0:M%nrank-1), rd2(0:M%nrank-1))
    sc2 = scount * ncols; rc2 = rcount * ncols
    sd2 = sdispl * ncols; rd2 = rdispl * ncols
    call MPI_ALLTOALLV(sdbuf, sc2, sd2, MPI_DOUBLE_PRECISION, &
         recv_data, rc2, rd2, MPI_DOUBLE_PRECISION, M%comm, info)
    deallocate(scount, rcount, sdispl, rdispl, pos, skbuf, sdbuf, sc2, rc2, sd2, rd2)
#else
    nr = ns
    allocate(recv_key(max(nr, 1)), recv_data(ncols, max(nr, 1)))
    if (ns > 0) then
       recv_key(1:ns) = send_key(1:ns)
       recv_data(:, 1:ns) = send_data(:, 1:ns)
    end if
#endif
  end subroutine route_records_dp

  ! ================================================================
  ! Memory and cleanup helpers
  ! ================================================================
  subroutine reserve_buf(buf, need)
    real(dp), allocatable, intent(inout) :: buf(:)
    integer, intent(in) :: need
    integer :: cur
    if (need <= 0) then
       if (.not. allocated(buf)) allocate(buf(1))
       return
    end if
    if (allocated(buf)) then
       cur = size(buf)
       if (cur >= need) return
       deallocate(buf)
    end if
    allocate(buf(need + need / 4))
  end subroutine reserve_buf

  subroutine link_free(K)
    type(mesh_link_t), intent(inout) :: K
    K%n = 0
    if (allocated(K%rank)) deallocate(K%rank)
    if (allocated(K%s0)) deallocate(K%s0)
    if (allocated(K%r0)) deallocate(K%r0)
    if (allocated(K%sb)) deallocate(K%sb)
    if (allocated(K%rb)) deallocate(K%rb)
    if (allocated(K%sd)) deallocate(K%sd)
    if (allocated(K%rd)) deallocate(K%rd)
    if (allocated(K%so)) deallocate(K%so)
    if (allocated(K%ro)) deallocate(K%ro)
  end subroutine link_free

  subroutine rmap_free(rm)
    type(ramses_map_t), intent(inout) :: rm
    rm%nsend = 0; rm%nrecv = 0
    rm%nleaf_send = 0; rm%nleaf_recv = 0
    if (allocated(rm%scount)) deallocate(rm%scount)
    if (allocated(rm%rcount)) deallocate(rm%rcount)
    if (allocated(rm%sdispl)) deallocate(rm%sdispl)
    if (allocated(rm%rdispl)) deallocate(rm%rdispl)
    if (allocated(rm%r_cell)) deallocate(rm%r_cell)
    if (allocated(rm%b_idx)) deallocate(rm%b_idx)
    if (allocated(rm%b_ix)) deallocate(rm%b_ix)
    if (allocated(rm%b_iy)) deallocate(rm%b_iy)
    if (allocated(rm%b_iz)) deallocate(rm%b_iz)
    if (allocated(rm%leaf_cell)) deallocate(rm%leaf_cell)
    if (allocated(rm%l_scount)) deallocate(rm%l_scount)
    if (allocated(rm%l_rcount)) deallocate(rm%l_rcount)
    if (allocated(rm%l_sdispl)) deallocate(rm%l_sdispl)
    if (allocated(rm%l_rdispl)) deallocate(rm%l_rdispl)
    if (allocated(rm%l_bidx)) deallocate(rm%l_bidx)
    if (allocated(rm%l_bix)) deallocate(rm%l_bix)
    if (allocated(rm%l_biy)) deallocate(rm%l_biy)
    if (allocated(rm%l_biz)) deallocate(rm%l_biz)
  end subroutine rmap_free

  subroutine level_free(L)
    type(fine_level_t), intent(inout) :: L
    L%n = 0; L%bps = 0; L%nb = 0; L%nb_all = 0_int64; L%h = 0.0d0
    L%n_open = 0; L%nbb = 0
    if (allocated(L%key)) deallocate(L%key)
    if (allocated(L%cut)) deallocate(L%cut)
    if (allocated(L%cv)) deallocate(L%cv)
    if (allocated(L%nbr)) deallocate(L%nbr)
    if (allocated(L%par)) deallocate(L%par)
    if (allocated(L%open)) deallocate(L%open)
    if (allocated(L%psi_re)) deallocate(L%psi_re)
    if (allocated(L%psi_im)) deallocate(L%psi_im)
    if (allocated(L%phi)) deallocate(L%phi)
    if (allocated(L%at)) deallocate(L%at)
    if (allocated(L%bb)) deallocate(L%bb)
    if (allocated(L%closed)) deallocate(L%closed)
    call link_free(L%gh)
    call link_free(L%pl)
    call rmap_free(L%rmap)
  end subroutine level_free

  subroutine fdm_fine_free()
    integer :: lv
    do lv = 1, MAX_LEV
       call level_free(g_mesh%lev(lv))
       if (allocated(g_snap(lv)%key)) deallocate(g_snap(lv)%key)
       if (allocated(g_snap(lv)%re)) deallocate(g_snap(lv)%re)
       if (allocated(g_snap(lv)%im)) deallocate(g_snap(lv)%im)
       g_snap(lv)%nb = 0
    end do
    if (allocated(g_mesh%near)) deallocate(g_mesh%near)
    if (allocated(g_mesh%trace)) deallocate(g_mesh%trace)
    if (allocated(g_mesh%sbuf)) deallocate(g_mesh%sbuf)
    if (allocated(g_mesh%rbuf)) deallocate(g_mesh%rbuf)
    g_mesh%initialized = .false.
    g_mesh%is_standalone_test = .false.
    g_mesh%mg_low = 1; g_mesh%base = 1; g_mesh%top = 1; g_mesh%first_wave = 1
    g_mesh%last_dtau = 0.0d0; g_mesh%mean_mass = 0.0d0; g_mesh%fluid_added = 0.0d0
    g_mesh%started = .false.; g_mesh%turns = 0; g_mesh%n_zoom = 0; g_mesh%zoom_box = 0.0d0
    g_mesh%cached_epoch = -1_i8b
    g_mesh%cached_ngrid = -1
    g_mesh%cached_first_igrid = -1
    g_have_snap = .false.
    g_step_valid = .false.
    g_step_have_ws = .false.
    g_step_aexp = 1.0d0
    if (allocated(g_step_ws)) deallocate(g_step_ws)
    if (allocated(g_step_wo)) deallocate(g_step_wo)
    call fdm_fine_clear_base_amp_theta()
    call fdm_fine_clear_pending_flags()
  end subroutine fdm_fine_free

  subroutine alloc_level_pad_range(M, l0, l1, arr)
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: l0, l1
    type(level_pad_t), intent(out) :: arr(MAX_LEV)
    integer :: lv, nblk
    do lv = l0, l1
       nblk = M%lev(lv)%nb
       allocate(arr(lv)%a(LO:HI, LO:HI, LO:HI, max(nblk, 1)))
       arr(lv)%a = 0.0d0
    end do
  end subroutine alloc_level_pad_range

  subroutine free_level_pad_range(l0, l1, arr)
    integer, intent(in) :: l0, l1
    type(level_pad_t), intent(inout) :: arr(MAX_LEV)
    integer :: lv
    do lv = l0, l1
       if (allocated(arr(lv)%a)) deallocate(arr(lv)%a)
    end do
  end subroutine free_level_pad_range

  subroutine alloc_level_cell_range(M, l0, l1, arr)
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: l0, l1
    type(level_cell_t), intent(out) :: arr(MAX_LEV)
    integer :: lv, nblk
    do lv = l0, l1
       nblk = M%lev(lv)%nb
       allocate(arr(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, max(nblk, 1)))
       arr(lv)%a = 0.0d0
    end do
  end subroutine alloc_level_cell_range

  subroutine free_level_cell_range(l0, l1, arr)
    integer, intent(in) :: l0, l1
    type(level_cell_t), intent(inout) :: arr(MAX_LEV)
    integer :: lv
    do lv = l0, l1
       if (allocated(arr(lv)%a)) deallocate(arr(lv)%a)
    end do
  end subroutine free_level_cell_range

  subroutine alloc_level_pad(M, arr)
    type(fine_mesh_t), intent(in) :: M
    type(level_pad_t), intent(out) :: arr(MAX_LEV)
    integer :: lv, nblk
    do lv = M%base, M%top
       nblk = M%lev(lv)%nb
       allocate(arr(lv)%a(LO:HI, LO:HI, LO:HI, max(nblk, 1)))
       arr(lv)%a = 0.0d0
    end do
  end subroutine alloc_level_pad

  subroutine free_level_pad(M, arr)
    type(fine_mesh_t), intent(in) :: M
    type(level_pad_t), intent(inout) :: arr(MAX_LEV)
    integer :: lv
    do lv = M%base, M%top
       if (allocated(arr(lv)%a)) deallocate(arr(lv)%a)
    end do
  end subroutine free_level_pad

  subroutine alloc_level_cell(M, arr)
    type(fine_mesh_t), intent(in) :: M
    type(level_cell_t), intent(out) :: arr(MAX_LEV)
    integer :: lv, nblk
    do lv = M%base, M%top
       nblk = M%lev(lv)%nb
       allocate(arr(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, max(nblk, 1)))
       arr(lv)%a = 0.0d0
    end do
  end subroutine alloc_level_cell

  subroutine free_level_cell(M, arr)
    type(fine_mesh_t), intent(in) :: M
    type(level_cell_t), intent(inout) :: arr(MAX_LEV)
    integer :: lv
    do lv = M%base, M%top
       if (allocated(arr(lv)%a)) deallocate(arr(lv)%a)
    end do
  end subroutine free_level_cell

  ! ================================================================
  ! Communication link construction (gh, pl)
  ! ================================================================
  subroutine link_make(K, sr, sk, sd, sb, ns, rr, rk, rd, rb, nr)
    type(mesh_link_t), intent(inout) :: K
    integer, intent(inout) :: sr(:), sd(:), sb(:), rr(:), rd(:), rb(:)
    integer(int64), intent(inout) :: sk(:), rk(:)
    integer, intent(in) :: ns, nr
    integer, allocatable :: tr(:), td(:), tb(:)
    integer(int64), allocatable :: tk(:)
    integer :: i, j, q, p, mx

    call link_free(K)
    mx = max(ns, nr, 1)
    allocate(tr(mx), td(mx), tb(mx), tk(mx))
    if (ns > 1) call msort_links(sr, sk, sd, sb, tr, tk, td, tb, 1, ns)
    if (nr > 1) call msort_links(rr, rk, rd, rb, tr, tk, td, tb, 1, nr)
    deallocate(tr, td, tb, tk)

    allocate(K%rank(max(ns + nr, 1)))
    K%n = 0
    i = 1; j = 1
    do while (i <= ns .or. j <= nr)
       if (j > nr) then
          q = sr(i)
       else if (i > ns) then
          q = rr(j)
       else
          q = min(sr(i), rr(j))
       end if
       do while (i <= ns)
          if (sr(i) /= q) exit
          i = i + 1
       end do
       do while (j <= nr)
          if (rr(j) /= q) exit
          j = j + 1
       end do
       K%n = K%n + 1
       K%rank(K%n) = q
    end do
    allocate(K%s0(0:K%n), K%r0(0:K%n))
    allocate(K%sb(max(ns, 1)), K%rb(max(nr, 1)))
    allocate(K%sd(max(ns, 1)), K%rd(max(nr, 1)))
    i = 1; j = 1
    do p = 0, K%n - 1
       K%s0(p) = i - 1
       K%r0(p) = j - 1
       do while (i <= ns)
          if (sr(i) /= K%rank(p + 1)) exit
          i = i + 1
       end do
       do while (j <= nr)
          if (rr(j) /= K%rank(p + 1)) exit
          j = j + 1
       end do
    end do
    K%s0(K%n) = ns
    K%r0(K%n) = nr
    if (ns > 0) then
       K%sb(1:ns) = sb(1:ns)
       K%sd(1:ns) = sd(1:ns)
    end if
    if (nr > 0) then
       K%rb(1:nr) = rb(1:nr)
       K%rd(1:nr) = rd(1:nr)
    end if
  end subroutine link_make

  pure function oct_have(cv, o) result(h)
    integer(int64), intent(in) :: cv
    integer, intent(in) :: o
    integer :: h, d, c(3)
    h = 0
    do d = 0, 26
       call dir_xyz(d, c)
       if (btest(cv, cm_oct_bit(iand(o, 1) + c(1), iand(ishft(o, -1), 1) + c(2), ishft(o, -2) + c(3)))) then
          h = ibset(h, d)
       end if
    end do
  end function oct_have

  subroutine link_ghosts(M, L, have)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    type(fine_level_t), intent(inout) :: L
    integer, intent(in) :: have(:)
    integer :: b, d, p(3), c(3), o, n_rem, n_open, q, m_mode, i, info
    integer(int64) :: k
    integer, allocatable :: sr(:), sd(:), sb(:), rr(:), rd(:), rb(:)
    integer(int64), allocatable :: sk(:), rk(:)

    if (allocated(L%nbr)) deallocate(L%nbr)
    if (allocated(L%open)) deallocate(L%open)
    call link_free(L%gh)
    allocate(L%nbr(0:26, max(L%nb, 1)), L%open(max(L%nb, 1)))
    n_rem = 0
    n_open = 0
    do b = 1, L%nb
       call cm_key_xyz(L%key(b), p)
       L%open(b) = .false.
       do d = 0, 26
          if (.not. btest(have(b), d)) then
             L%nbr(d, b) = -1
             L%open(b) = .true.
          else
             call dir_xyz(d, c)
             k = cm_key(modulo(p(1) + c(1) + L%bps, L%bps), &
                        modulo(p(2) + c(2) + L%bps, L%bps), &
                        modulo(p(3) + c(3) + L%bps, L%bps))
             o = owner_of(L%cut, M%nrank, k)
             if (o == M%me) then
                L%nbr(d, b) = find_key(L%key, L%nb, k)
                if (L%nbr(d, b) < 0) error stop 'fdm_fine_wave: missing local neighbor block'
             else
                L%nbr(d, b) = -2
                n_rem = n_rem + 1
             end if
          end if
       end do
       if (L%open(b)) n_open = n_open + 1
    end do
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(n_open, L%n_open, 1, MPI_INTEGER, MPI_MAX, M%comm, info)
#else
    L%n_open = n_open
#endif

    allocate(sr(max(n_rem, 1)), sk(max(n_rem, 1)), sd(max(n_rem, 1)), sb(max(n_rem, 1)))
    allocate(rr(max(n_rem, 1)), rk(max(n_rem, 1)), rd(max(n_rem, 1)), rb(max(n_rem, 1)))
    q = 0
    do b = 1, L%nb
       call cm_key_xyz(L%key(b), p)
       do d = 0, 26
          if (L%nbr(d, b) /= -2) cycle
          call dir_xyz(d, c)
          k = cm_key(modulo(p(1) + c(1) + L%bps, L%bps), &
                     modulo(p(2) + c(2) + L%bps, L%bps), &
                     modulo(p(3) + c(3) + L%bps, L%bps))
          o = owner_of(L%cut, M%nrank, k)
          q = q + 1
          rr(q) = o; rk(q) = L%key(b); rd(q) = d;      rb(q) = b
          sr(q) = o; sk(q) = k;        sd(q) = 26 - d; sb(q) = b
       end do
    end do
    call link_make(L%gh, sr, sk, sd, sb, n_rem, rr, rk, rd, rb, n_rem)
    deallocate(sr, sk, sd, sb, rr, rk, rd, rb)

    allocate(L%gh%so(0:n_rem, CM_NMODE), L%gh%ro(0:n_rem, CM_NMODE))
    do m_mode = 1, CM_NMODE
       L%gh%so(0, m_mode) = 0
       L%gh%ro(0, m_mode) = 0
       do i = 1, n_rem
          L%gh%so(i, m_mode) = L%gh%so(i - 1, m_mode) + region_len(L%gh%sd(i), m_mode)
          L%gh%ro(i, m_mode) = L%gh%ro(i - 1, m_mode) + region_len(L%gh%rd(i), m_mode)
       end do
    end do
  end subroutine link_ghosts

  subroutine link_parents(M, lv)
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    integer :: c, b, o, own, nr, ns, i
    integer(int64) :: pk, ck
    integer, allocatable :: sr(:), sd(:), sb(:), rr(:), rd(:), rb(:)
    integer(int64), allocatable :: sk(:), rk(:)

    associate(CL => M%lev(lv), PL => M%lev(lv - 1))
      if (allocated(CL%par)) deallocate(CL%par)
      call link_free(CL%pl)
      allocate(CL%par(max(CL%nb, 1)))
      allocate(rr(max(CL%nb, 1)), rk(max(CL%nb, 1)), rd(max(CL%nb, 1)), rb(max(CL%nb, 1)))
      allocate(sr(max(PL%nb*8, 1)), sk(max(PL%nb*8, 1)), sd(max(PL%nb*8, 1)), sb(max(PL%nb*8, 1)))
      nr = 0
      do c = 1, CL%nb
         pk = ishft(CL%key(c), -3)
         own = owner_of(PL%cut, M%nrank, pk)
         if (own == M%me) then
            CL%par(c) = find_key(PL%key, PL%nb, pk)
            if (CL%par(c) < 0) error stop 'fdm_fine_wave: missing local parent block'
         else
            CL%par(c) = -1
            nr = nr + 1
            rr(nr) = own; rk(nr) = CL%key(c); rd(nr) = int(iand(CL%key(c), 7_int64)); rb(nr) = c
         end if
      end do
      ns = 0
      do b = 1, PL%nb
         do o = 0, 7
            if (.not. btest(PL%cv(b), cm_oct_bit(iand(o, 1), iand(ishft(o, -1), 1), ishft(o, -2)))) cycle
            ck = ior(ishft(PL%key(b), 3), int(o, int64))
            own = owner_of(CL%cut, M%nrank, ck)
            if (own /= M%me) then
               ns = ns + 1
               sr(ns) = own; sk(ns) = ck; sd(ns) = o; sb(ns) = b
            end if
         end do
      end do
      call link_make(CL%pl, sr, sk, sd, sb, ns, rr, rk, rd, rb, nr)
      deallocate(sr, sk, sd, sb, rr, rk, rd, rb)

      allocate(CL%pl%so(0:ns, 1), CL%pl%ro(0:nr, 1))
      CL%pl%so(0, 1) = 0
      CL%pl%ro(0, 1) = 0
      do i = 1, ns
         if (oct_have(PL%cv(CL%pl%sb(i)), CL%pl%sd(i)) /= ALL_DIRS) then
            CL%pl%so(i, 1) = CL%pl%so(i - 1, 1) + PATCH8
         else
            CL%pl%so(i, 1) = CL%pl%so(i - 1, 1)
         end if
      end do
      do i = 1, nr
         if (CL%open(CL%pl%rb(i))) then
            CL%pl%ro(i, 1) = CL%pl%ro(i - 1, 1) + PATCH8
         else
            CL%pl%ro(i, 1) = CL%pl%ro(i - 1, 1)
         end if
      end do
    end associate
  end subroutine link_parents

  ! ================================================================
  ! Borders & Symmetric Operator L = v^-1 G^T w G
  ! ================================================================
  pure function open_side_d(L, b, d, a, s) result(is_open)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b, d, a, s
    logical :: is_open
    integer :: dn
    if (s == 1) then
       dn = d + STEP_D(a)
    else
       dn = d - STEP_D(a)
    end if
    is_open = (L%nbr(dn, b) == -1)
  end function open_side_d

  pure function border_share(L, b, c_in, a) result(sh)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b, c_in(0:2), a
    real(dp) :: sh
    integer :: lo_c(0:2), hi_c(0:2), d, x
    lo_c = c_in; hi_c = c_in
    lo_c(a) = lo_c(a) - 1
    hi_c(a) = hi_c(a) + 1
    if (cm_covered(L%cv(b), lo_c(0), lo_c(1), lo_c(2)) .or. &
        cm_covered(L%cv(b), hi_c(0), hi_c(1), hi_c(2))) then
       sh = -1.0d0 / 24.0d0
       return
    end if
    d = 13
    do x = 0, 2
       if (c_in(x) < 0) then
          d = d - STEP_D(x)
       else if (c_in(x) >= NB) then
          d = d + STEP_D(x)
       end if
    end do
    if ((c_in(a) == 0 .and. open_side_d(L, b, d, a, 0)) .or. &
        (c_in(a) == NB - 1 .and. open_side_d(L, b, d, a, 1))) then
       sh = 1.0d0 / 12.0d0
    else
       sh = 0.0d0
    end if
  end function border_share

  pure function row_at(L, b, a, n, u, v) result(kind_id)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b, a, n, u, v
    integer :: kind_id, c(0:2)
    logical :: below, above, cov_m1, cov_0, cov_m2, cov_p1
    c(modulo(a + 1, 3)) = u
    c(modulo(a + 2, 3)) = v
    below = open_side_d(L, b, 13, a, 0)
    above = open_side_d(L, b, 13, a, 1)
    if (n == NB) then
       if (above) then; kind_id = R_B1; else; kind_id = R_NONE; end if
       return
    end if
    if (n == 0 .and. below) then; kind_id = R_B0; return; end if
    if (n == 1 .and. below) then; kind_id = R_C0; return; end if
    if (n == NB - 1 .and. above) then; kind_id = R_C1; return; end if
    c(a) = n - 1; cov_m1 = cm_covered(L%cv(b), c(0), c(1), c(2))
    c(a) = n;     cov_0  = cm_covered(L%cv(b), c(0), c(1), c(2))
    if (cov_m1 .or. cov_0) then; kind_id = R_NONE; return; end if
    if (n > 0) then
       c(a) = n - 2; cov_m2 = cm_covered(L%cv(b), c(0), c(1), c(2))
       if (cov_m2) then; kind_id = R_A0; return; end if
    end if
    c(a) = n + 1; cov_p1 = cm_covered(L%cv(b), c(0), c(1), c(2))
    if (cov_p1) then; kind_id = R_A1; else; kind_id = R_PLAIN; end if
  end function row_at

  subroutine build_border_block(L, b, BB)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b
    type(border_block_t), intent(out) :: BB
    integer :: i, j, k, a, a1, a2, n, q, u, v, s, kind_id, c(0:2)
    real(dp) :: wval, fac

    do k = 0, NB - 1
       do j = 0, NB - 1
          do i = 0, NB - 1
             c = [i, j, k]
             BB%v(i, j, k) = 1.0d0 + border_share(L, b, c, 0) + border_share(L, b, c, 1) + border_share(L, b, c, 2)
          end do
       end do
    end do
    do a = 0, 2
       a1 = modulo(a + 1, 3)
       a2 = modulo(a + 2, 3)
       do n = 0, NB
          do q = 0, 3
             BB%kind(n, q, a) = row_at(L, b, a, n, 4*iand(q, 1), 4*ishft(q, -1))
          end do
          do v = 0, NB - 1
             do u = 0, NB - 1
                kind_id = BB%kind(n, 2*ishft(v, -2) + ishft(u, -2), a)
                wval = ROW_W(kind_id)
                c(a1) = u; c(a2) = v
                if (kind_id /= R_NONE) then
                   if (kind_id == R_B0 .or. kind_id == R_B1) then
                      fac = 1.0d0
                   else
                      fac = 0.5d0
                   end if
                   do s = 0, 1
                      if (kind_id == R_B0 + s) cycle
                      c(a) = n - 1 + s
                      wval = wval + ROW_W(kind_id) * fac * (border_share(L, b, c, a1) + border_share(L, b, c, a2))
                   end do
                end if
                BB%w(n, u, v, a) = wval
             end do
          end do
       end do
    end do
  end subroutine build_border_block

  subroutine find_near_blocks(M)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer :: low, b, turn, info
    real(dp), allocatable :: flag(:,:,:,:)

    if (allocated(M%near)) deallocate(M%near)
    if (M%first_wave <= M%base .or. M%top < M%first_wave) return
    low = M%first_wave - 1
    if (low > M%top) return
    associate(L => M%lev(low))
      allocate(M%near(max(L%nb, 1)))
      do b = 1, L%nb
         M%near(b) = (L%cv(b) /= 0_int64)
      end do
      allocate(flag(LO:HI, LO:HI, LO:HI, max(L%nb, 1)))
      do turn = 1, 2
         do b = 1, L%nb
            if (M%near(b)) then
               flag(:,:,:,b) = 1.0d0
            else
               flag(:,:,:,b) = 0.0d0
            end if
            if (L%open(b)) then
               flag(:,:,:,b) = 0.0d0
               if (M%near(b)) flag(0:NB-1, 0:NB-1, 0:NB-1, b) = 1.0d0
            end if
         end do
         call cm_exchange(M, low, flag, CM_A2)
         do b = 1, L%nb
            if (.not. M%near(b)) then
               if (any(flag(:,:,:,b) /= 0.0d0)) M%near(b) = .true.
            end if
         end do
      end do
      deallocate(flag)
    end associate
  end subroutine find_near_blocks

  subroutine find_borders(M)
    type(fine_mesh_t), intent(inout) :: M
    integer :: lv, b, nbb
    do lv = M%base, M%top
       associate(L => M%lev(lv))
         if (allocated(L%at)) deallocate(L%at)
         if (allocated(L%bb)) deallocate(L%bb)
         if (allocated(L%closed)) deallocate(L%closed)
         allocate(L%at(max(L%nb, 1)))
         nbb = 0
         do b = 1, L%nb
            if (L%open(b) .or. L%cv(b) /= 0_int64) then
               nbb = nbb + 1
               L%at(b) = nbb
            else
               L%at(b) = 0
            end if
         end do
         L%nbb = nbb
         allocate(L%bb(max(nbb, 1)))
         !$omp parallel do schedule(dynamic,4) if(nbb >= 16)
         do b = 1, L%nb
            if (L%at(b) > 0) call build_border_block(L, b, L%bb(L%at(b)))
         end do
         !$omp end parallel do
         if (lv > M%base .and. lv == M%first_wave - 1 .and. M%top >= M%first_wave) then
            allocate(L%closed(max(nbb, 1)))
            if (nbb > 0) L%closed(1:nbb) = L%bb(1:nbb)
            do b = 1, L%nb
               if (L%open(b) .and. L%at(b) > 0) then
                  where (L%closed(L%at(b))%kind >= R_B0)
                     L%closed(L%at(b))%kind = R_NONE
                  end where
               end if
            end do
         end if
       end associate
    end do
    call find_near_blocks(M)
  end subroutine find_borders

  pure function cell_weight(L, b, i, j, k) result(w)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b, i, j, k
    real(dp) :: w
    if (L%at(b) == 0) then
       w = 1.0d0
    else
       w = L%bb(L%at(b))%v(i, j, k)
    end if
  end function cell_weight

  ! ================================================================
  ! Non-blocking MPI ghost exchange and adjoint fold
  ! ================================================================
  subroutine msg_start(M, K, s0, so, r0, ro, len_fix, rq, nq)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    type(mesh_link_t), intent(in) :: K
    integer, intent(in) :: s0(0:K%n), r0(0:K%n), len_fix
    integer, intent(in), optional :: so(0:), ro(0:)
    integer, intent(out) :: rq(:), nq
    integer :: p, a, b, info
    nq = 0
#ifndef WITHOUTMPI
    do p = 1, K%n
       if (present(ro)) then
          a = ro(r0(p - 1))
          b = ro(r0(p))
       else
          a = r0(p - 1) * len_fix
          b = r0(p) * len_fix
       end if
       if (b > a) then
          nq = nq + 1
          call MPI_IRECV(M%rbuf(a + 1), b - a, MPI_DOUBLE_PRECISION, K%rank(p), 7301, M%comm, rq(nq), info)
       end if
    end do
    do p = 1, K%n
       if (present(so)) then
          a = so(s0(p - 1))
          b = so(s0(p))
       else
          a = s0(p - 1) * len_fix
          b = s0(p) * len_fix
       end if
       if (b > a) then
          nq = nq + 1
          call MPI_ISEND(M%sbuf(a + 1), b - a, MPI_DOUBLE_PRECISION, K%rank(p), 7301, M%comm, rq(nq), info)
       end if
    end do
#endif
  end subroutine msg_start

  subroutine cm_exchange(M, lv, a, mode)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv, mode
    real(dp), intent(inout) :: a(LO:HI, LO:HI, LO:HI, *)
    integer :: w, ns, nr, i, j, k, pos, b, d, n_nb, nq, info
    integer :: lo_b(3), len_b(3), sh_b(3)
    integer, allocatable :: rq(:)

    w = mode_w(mode)
    associate(L => M%lev(lv), LGH => M%lev(lv)%gh)
      ns = LGH%s0(LGH%n)
      nr = LGH%r0(LGH%n)
      if (LGH%n > 0) then
         allocate(rq(max(2*LGH%n, 1)))
         call reserve_buf(M%sbuf, LGH%so(ns, mode))
         call reserve_buf(M%rbuf, LGH%ro(nr, mode))
         !$omp parallel do private(pos,lo_b,len_b,sh_b,k,j,b) schedule(static) if(ns > 64)
         do i = 1, ns
            if (LGH%so(i, mode) == LGH%so(i - 1, mode)) cycle
            b = LGH%sb(i)
            call region_box(LGH%sd(i), w, lo_b, len_b, sh_b)
            pos = LGH%so(i - 1, mode)
            do k = lo_b(3), lo_b(3) + len_b(3) - 1
               do j = lo_b(2), lo_b(2) + len_b(2) - 1
                  M%sbuf(pos + 1 : pos + len_b(1)) = &
                       a(lo_b(1)+sh_b(1) : lo_b(1)+sh_b(1)+len_b(1)-1, j+sh_b(2), k+sh_b(3), b)
                  pos = pos + len_b(1)
               end do
            end do
         end do
         !$omp end parallel do
         call msg_start(M, LGH, LGH%s0, LGH%so(:, mode), LGH%r0, LGH%ro(:, mode), 0, rq, nq)
      end if
      !$omp parallel do private(d,n_nb,lo_b,len_b,sh_b,k,j,i) schedule(static) if(L%nb >= 16)
      do b = 1, L%nb
         do d = 0, 26
            n_nb = L%nbr(d, b)
            if (n_nb < 0 .or. region_len(d, mode) == 0) cycle
            call region_box(d, w, lo_b, len_b, sh_b)
            do k = lo_b(3), lo_b(3) + len_b(3) - 1
               do j = lo_b(2), lo_b(2) + len_b(2) - 1
                  do i = lo_b(1), lo_b(1) + len_b(1) - 1
                     a(i, j, k, b) = a(i + sh_b(1), j + sh_b(2), k + sh_b(3), n_nb)
                  end do
               end do
            end do
         end do
      end do
      !$omp end parallel do
      if (LGH%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         !$omp parallel do private(pos,lo_b,len_b,sh_b,k,j,b) schedule(static) if(nr > 64)
         do i = 1, nr
            if (LGH%ro(i, mode) == LGH%ro(i - 1, mode)) cycle
            b = LGH%rb(i)
            call region_box(LGH%rd(i), w, lo_b, len_b, sh_b)
            pos = LGH%ro(i - 1, mode)
            do k = lo_b(3), lo_b(3) + len_b(3) - 1
               do j = lo_b(2), lo_b(2) + len_b(2) - 1
                  a(lo_b(1) : lo_b(1)+len_b(1)-1, j, k, b) = &
                       M%rbuf(pos + 1 : pos + len_b(1))
                  pos = pos + len_b(1)
               end do
            end do
         end do
         !$omp end parallel do
      end if
    end associate
  end subroutine cm_exchange

  subroutine cm_fold(M, lv, a, mode)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv, mode
    real(dp), intent(inout) :: a(LO:HI, LO:HI, LO:HI, *)
    integer :: w, ns, nr, i, j, k, pos, b, d, n_nb, nq, info
    integer :: lo_b(3), len_b(3), sh_b(3)
    integer, allocatable :: rq(:)

    w = mode_w(mode)
    associate(L => M%lev(lv), LGH => M%lev(lv)%gh)
      ns = LGH%s0(LGH%n)
      nr = LGH%r0(LGH%n)
      if (LGH%n > 0) then
         allocate(rq(max(2*LGH%n, 1)))
         call reserve_buf(M%sbuf, LGH%ro(nr, mode))
         call reserve_buf(M%rbuf, LGH%so(ns, mode))
         !$omp parallel do private(pos,lo_b,len_b,sh_b,k,j,b) schedule(static) if(nr > 64)
         do i = 1, nr
            if (LGH%ro(i, mode) == LGH%ro(i - 1, mode)) cycle
            b = LGH%rb(i)
            call region_box(LGH%rd(i), w, lo_b, len_b, sh_b)
            pos = LGH%ro(i - 1, mode)
            do k = lo_b(3), lo_b(3) + len_b(3) - 1
               do j = lo_b(2), lo_b(2) + len_b(2) - 1
                  M%sbuf(pos + 1 : pos + len_b(1)) = &
                       a(lo_b(1) : lo_b(1)+len_b(1)-1, j, k, b)
                  pos = pos + len_b(1)
               end do
            end do
         end do
         !$omp end parallel do
         call msg_start(M, LGH, LGH%r0, LGH%ro(:, mode), LGH%s0, LGH%so(:, mode), 0, rq, nq)
      end if
      ! Serial over target block b prevents races on overlapping cells
      !$omp parallel do private(d,n_nb,lo_b,len_b,sh_b,k,j,i) schedule(static) if(L%nb >= 16)
      do b = 1, L%nb
         do d = 0, 26
            n_nb = L%nbr(d, b)
            if (n_nb < 0 .or. region_len(d, mode) == 0) cycle
            call region_box(26 - d, w, lo_b, len_b, sh_b)
            do k = lo_b(3), lo_b(3) + len_b(3) - 1
               do j = lo_b(2), lo_b(2) + len_b(2) - 1
                  do i = lo_b(1), lo_b(1) + len_b(1) - 1
                     a(i + sh_b(1), j + sh_b(2), k + sh_b(3), b) = &
                          a(i + sh_b(1), j + sh_b(2), k + sh_b(3), b) + a(i, j, k, n_nb)
                  end do
               end do
            end do
         end do
      end do
      !$omp end parallel do
      if (LGH%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         do i = 1, ns
            if (LGH%so(i, mode) == LGH%so(i - 1, mode)) cycle
            b = LGH%sb(i)
            call region_box(LGH%sd(i), w, lo_b, len_b, sh_b)
            pos = LGH%so(i - 1, mode)
            do k = lo_b(3), lo_b(3) + len_b(3) - 1
               do j = lo_b(2), lo_b(2) + len_b(2) - 1
                  a(lo_b(1)+sh_b(1) : lo_b(1)+sh_b(1)+len_b(1)-1, j+sh_b(2), k+sh_b(3), b) = &
                       a(lo_b(1)+sh_b(1) : lo_b(1)+sh_b(1)+len_b(1)-1, j+sh_b(2), k+sh_b(3), b) + &
                       M%rbuf(pos + 1 : pos + len_b(1))
                  pos = pos + len_b(1)
               end do
            end do
         end do
      end if
    end associate
  end subroutine cm_fold

  ! ================================================================
  ! Inter-level transfer kernels (mean, border, adjoint, centre)
  ! ================================================================
  pure subroutine mean_block_pad(a, m)
    real(dp), intent(in) :: a(LO:HI, LO:HI, LO:HI)
    real(dp), intent(out) :: m(0:3, 0:3, 0:3)
    integer :: i, j, k
    do k = 0, 3
       do j = 0, 3
          do i = 0, 3
             m(i, j, k) = 0.125d0 * ( &
                  (a(2*i, 2*j,   2*k  ) + a(2*i+1, 2*j,   2*k  )) + &
                  (a(2*i, 2*j+1, 2*k  ) + a(2*i+1, 2*j+1, 2*k  )) + &
                  (a(2*i, 2*j,   2*k+1) + a(2*i+1, 2*j,   2*k+1)) + &
                  (a(2*i, 2*j+1, 2*k+1) + a(2*i+1, 2*j+1, 2*k+1)) )
          end do
       end do
    end do
  end subroutine mean_block_pad

  pure subroutine mean_block_cell(a, m)
    real(dp), intent(in) :: a(0:NB-1, 0:NB-1, 0:NB-1)
    real(dp), intent(out) :: m(0:3, 0:3, 0:3)
    integer :: i, j, k
    do k = 0, 3
       do j = 0, 3
          do i = 0, 3
             m(i, j, k) = 0.125d0 * ( &
                  (a(2*i, 2*j,   2*k  ) + a(2*i+1, 2*j,   2*k  )) + &
                  (a(2*i, 2*j+1, 2*k  ) + a(2*i+1, 2*j+1, 2*k  )) + &
                  (a(2*i, 2*j,   2*k+1) + a(2*i+1, 2*j,   2*k+1)) + &
                  (a(2*i, 2*j+1, 2*k+1) + a(2*i+1, 2*j+1, 2*k+1)) )
          end do
       end do
    end do
  end subroutine mean_block_cell

  pure subroutine max_block_cell(a, m)
    real(dp), intent(in) :: a(0:NB-1, 0:NB-1, 0:NB-1)
    real(dp), intent(out) :: m(0:3, 0:3, 0:3)
    integer :: i, j, k
    do k = 0, 3
       do j = 0, 3
          do i = 0, 3
             m(i, j, k) = max( &
                  max(max(a(2*i, 2*j,   2*k  ), a(2*i+1, 2*j,   2*k  )), &
                      max(a(2*i, 2*j+1, 2*k  ), a(2*i+1, 2*j+1, 2*k  ))), &
                  max(max(a(2*i, 2*j,   2*k+1), a(2*i+1, 2*j,   2*k+1)), &
                      max(a(2*i, 2*j+1, 2*k+1), a(2*i+1, 2*j+1, 2*k+1))) )
          end do
       end do
    end do
  end subroutine max_block_cell

  pure subroutine centre_block_pad(a, m)
    real(dp), intent(in) :: a(LO:HI, LO:HI, LO:HI)
    real(dp), intent(out) :: m(0:3, 0:3, 0:3)
    real(dp) :: t1(0:3, 0:7, 0:7), t2(0:3, 0:3, 0:7), w(0:3)
    integer :: i, j, k, q, i0
    do k = 0, 7
       do j = 0, 7
          do i = 0, 3
             if (i == 0) then; i0 = 0; w = CTR_SIDE0
             else if (i == 1) then; i0 = 1; w = CTR_MID
             else if (i == 2) then; i0 = 3; w = CTR_MID
             else; i0 = 4; w = CTR_SIDE1; end if
             t1(i, j, k) = w(0)*a(i0,j,k) + w(1)*a(i0+1,j,k) + w(2)*a(i0+2,j,k) + w(3)*a(i0+3,j,k)
          end do
       end do
    end do
    t2 = 0.0d0
    do k = 0, 7
       do j = 0, 3
          if (j == 0) then; i0 = 0; w = CTR_SIDE0
          else if (j == 1) then; i0 = 1; w = CTR_MID
          else if (j == 2) then; i0 = 3; w = CTR_MID
          else; i0 = 4; w = CTR_SIDE1; end if
          do q = 0, 3
             t2(:, j, k) = t2(:, j, k) + w(q) * t1(:, i0 + q, k)
          end do
       end do
    end do
    m = 0.0d0
    do k = 0, 3
       if (k == 0) then; i0 = 0; w = CTR_SIDE0
       else if (k == 1) then; i0 = 1; w = CTR_MID
       else if (k == 2) then; i0 = 3; w = CTR_MID
       else; i0 = 4; w = CTR_SIDE1; end if
       do q = 0, 3
          m(:, :, k) = m(:, :, k) + w(q) * t2(:, :, i0 + q)
       end do
    end do
  end subroutine centre_block_pad

  pure subroutine get_patch8(a, o, c)
    real(dp), intent(in) :: a(LO:HI, LO:HI, LO:HI)
    integer, intent(in) :: o
    real(dp), intent(out) :: c(0:7, 0:7, 0:7)
    integer :: i0, j0, k0
    i0 = 4*iand(o, 1) - 2
    j0 = 4*iand(ishft(o, -1), 1) - 2
    k0 = 4*ishft(o, -2) - 2
    c = a(i0:i0+7, j0:j0+7, k0:k0+7)
  end subroutine get_patch8

  pure subroutine add_patch8(a, o, c)
    real(dp), intent(inout) :: a(LO:HI, LO:HI, LO:HI)
    integer, intent(in) :: o
    real(dp), intent(in) :: c(0:7, 0:7, 0:7)
    integer :: i0, j0, k0
    i0 = 4*iand(o, 1) - 2
    j0 = 4*iand(ishft(o, -1), 1) - 2
    k0 = 4*ishft(o, -2) - 2
    a(i0:i0+7, j0:j0+7, k0:k0+7) = a(i0:i0+7, j0:j0+7, k0:k0+7) + c
  end subroutine add_patch8

  pure subroutine get_patch4(a, o, c)
    real(dp), intent(in) :: a(LO:HI, LO:HI, LO:HI)
    integer, intent(in) :: o
    real(dp), intent(out) :: c(0:3, 0:3, 0:3)
    integer :: i0, j0, k0
    i0 = 4*iand(o, 1)
    j0 = 4*iand(ishft(o, -1), 1)
    k0 = 4*ishft(o, -2)
    c = a(i0:i0+3, j0:j0+3, k0:k0+3)
  end subroutine get_patch4

  subroutine border_in_block(L, b, c_flat, p)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b
    real(dp), intent(in) :: c_flat(0:511)
    real(dp), intent(inout) :: p(LO:HI, LO:HI, LO:HI)
    integer :: a, s, q, u, v, j, c1, c2, ca, base_idx, pos, idx_c
    real(dp) :: t, wx(0:2), wy(0:2)
    integer :: ci(0:2), c_step(0:4)
    c_step = [1, 8, 64, 1, 8]
    do a = 0, 2
       c1 = c_step(a + 1)
       c2 = c_step(a + 2)
       do s = 0, 1
          if (.not. open_side_d(L, b, 13, a, s)) cycle
          do q = 0, 1
             if (s == 1) then
                ca = 6 + q
                pos = NB + q
             else
                ca = 1 - q
                pos = -1 - q
             end if
             do v = 0, NB - 1
                wy = ROW3(:, iand(v, 1))
                do u = 0, NB - 1
                   wx = ROW3(:, iand(u, 1))
                   base_idx = c_step(a)*ca + c2*(1 + ishft(v, -1)) + c1*(1 + ishft(u, -1))
                   t = 0.0d0
                   do j = 0, 2
                      idx_c = base_idx + j*c2
                      t = t + wy(j)*(wx(0)*c_flat(idx_c) + wx(1)*c_flat(idx_c+c1) + wx(2)*c_flat(idx_c+2*c1))
                   end do
                   ci(a) = pos
                   ci(modulo(a + 1, 3)) = u
                   ci(modulo(a + 2, 3)) = v
                   p(ci(0), ci(1), ci(2)) = t
                end do
             end do
          end do
       end do
    end do
  end subroutine border_in_block

  subroutine border_out_block_mode(L, b, p, fac, flat, c_flat)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b
    real(dp), intent(in) :: p(LO:HI, LO:HI, LO:HI), fac
    logical, intent(in) :: flat
    real(dp), intent(out) :: c_flat(0:511)
    integer :: a, s, q, u, v, j, c1, c2, ca, base_idx, pos, idx_c
    real(dp) :: t, wx(0:2), wy(0:2)
    real(dp), parameter :: ONE3(0:2) = [0.0d0, 1.0d0, 0.0d0]
    integer :: ci(0:2), c_step(0:4)
    c_step = [1, 8, 64, 1, 8]
    c_flat = 0.0d0
    do a = 0, 2
       c1 = c_step(a + 1)
       c2 = c_step(a + 2)
       do s = 0, 1
          if (.not. open_side_d(L, b, 13, a, s)) cycle
          do q = 0, 1
             if (s == 1) then
                ca = 6 + q
                pos = NB + q
             else
                ca = 1 - q
                pos = -1 - q
             end if
             do v = 0, NB - 1
                if (flat) then
                   wy = ONE3
                else
                   wy = ROW3(:, iand(v, 1))
                end if
                do u = 0, NB - 1
                   if (flat) then
                      wx = ONE3
                   else
                      wx = ROW3(:, iand(u, 1))
                   end if
                   ci(a) = pos
                   ci(modulo(a + 1, 3)) = u
                   ci(modulo(a + 2, 3)) = v
                   t = fac * p(ci(0), ci(1), ci(2))
                   base_idx = c_step(a)*ca + c2*(1 + ishft(v, -1)) + c1*(1 + ishft(u, -1))
                   do j = 0, 2
                      idx_c = base_idx + j*c2
                      c_flat(idx_c)      = c_flat(idx_c)      + wy(j)*wx(0)*t
                      c_flat(idx_c + c1) = c_flat(idx_c + c1) + wy(j)*wx(1)*t
                      c_flat(idx_c+2*c1) = c_flat(idx_c+2*c1) + wy(j)*wx(2)*t
                   end do
                end do
             end do
          end do
       end do
    end do
  end subroutine border_out_block_mode

  subroutine border_out_block(L, b, p, fac, c_flat)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b
    real(dp), intent(in) :: p(LO:HI, LO:HI, LO:HI), fac
    real(dp), intent(out) :: c_flat(0:511)
    call border_out_block_mode(L, b, p, fac, .false., c_flat)
  end subroutine border_out_block

  pure subroutine centre_block_pad_inside(a, m)
    real(dp), intent(in) :: a(LO:HI, LO:HI, LO:HI)
    real(dp), intent(out) :: m(0:3, 0:3, 0:3)
    real(dp) :: c(0:7, 0:7, 0:7), t1(0:3, 0:7, 0:7), t2(0:3, 0:3, 0:7)
    real(dp) :: w(0:3)
    integer :: i, j, k, i0, q
    integer, parameter :: OWN0(0:3) = [0, 0, 4, 4]
    c = a(0:7, 0:7, 0:7)
    do k = 0, 7
       do j = 0, 7
          do i = 0, 3
             i0 = OWN0(i)
             if (iand(i, 1) == 0) then; w = CTR_SIDE0; else; w = CTR_SIDE1; end if
             t1(i, j, k) = w(0)*c(i0,j,k) + w(1)*c(i0+1,j,k) + w(2)*c(i0+2,j,k) + w(3)*c(i0+3,j,k)
          end do
       end do
    end do
    t2 = 0.0d0
    do k = 0, 7
       do j = 0, 3
          i0 = OWN0(j)
          if (iand(j, 1) == 0) then; w = CTR_SIDE0; else; w = CTR_SIDE1; end if
          do q = 0, 3
             t2(:, j, k) = t2(:, j, k) + w(q)*t1(:, i0 + q, k)
          end do
       end do
    end do
    m = 0.0d0
    do k = 0, 3
       i0 = OWN0(k)
       if (iand(k, 1) == 0) then; w = CTR_SIDE0; else; w = CTR_SIDE1; end if
       do q = 0, 3
          m(:, :, k) = m(:, :, k) + w(q)*t2(:, :, i0 + q)
       end do
    end do
  end subroutine centre_block_pad_inside

  pure subroutine interp_centre_ghosts_patch8(c, f)
    real(dp), intent(in) :: c(0:7, 0:7, 0:7)
    real(dp), intent(out) :: f(LO:HI, LO:HI, LO:HI)
    real(dp) :: w(0:4, LO:HI), t1(LO:HI, 0:7, 0:7), t2(LO:HI, LO:HI, 0:7)
    integer, parameter :: I0_12(LO:HI) = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 3, 3]
    integer :: i, j, k, q, i0
    w(:, -2) = SIDE5(:, 0, 0)
    w(:, -1) = SIDE5(:, 1, 0)
    do i = 0, 7
       w(:, i) = ROW5(:, iand(i, 1))
    end do
    w(:, 8) = SIDE5(:, 0, 1)
    w(:, 9) = SIDE5(:, 1, 1)
    do k = 0, 7
       do j = 0, 7
          do i = LO, HI
             i0 = I0_12(i)
             t1(i, j, k) = w(0,i)*c(i0,j,k) + w(1,i)*c(i0+1,j,k) + w(2,i)*c(i0+2,j,k) + &
                  w(3,i)*c(i0+3,j,k) + w(4,i)*c(i0+4,j,k)
          end do
       end do
    end do
    t2 = 0.0d0
    do k = 0, 7
       do j = LO, HI
          i0 = I0_12(j)
          do q = 0, 4
             t2(:, j, k) = t2(:, j, k) + w(q, j)*t1(:, i0 + q, k)
          end do
       end do
    end do
    f = 0.0d0
    do k = LO, HI
       i0 = I0_12(k)
       do q = 0, 4
          f(:, :, k) = f(:, :, k) + w(q, k)*t2(:, :, i0 + q)
       end do
    end do
  end subroutine interp_centre_ghosts_patch8

  pure subroutine refine_patch_quad(nc, c, f)
    integer, intent(in) :: nc
    real(dp), intent(in) :: c(0:nc-1, 0:nc-1, 0:nc-1)
    real(dp), intent(out) :: f(0:2*nc-5, 0:2*nc-5, 0:2*nc-5)
    integer :: nf, i, j, k
    real(dp) :: s, t1(0:2*nc-5, 0:nc-1, 0:nc-1), t2(0:2*nc-5, 0:2*nc-5, 0:nc-1)
    nf = 2*nc - 4
    do k = 0, nc - 1
       do j = 0, nc - 1
          do i = 1, nc - 2
             s = 0.125d0 * (c(i+1, j, k) - c(i-1, j, k))
             t1(2*i-2, j, k) = c(i, j, k) - s
             t1(2*i-1, j, k) = c(i, j, k) + s
          end do
       end do
    end do
    do k = 0, nc - 1
       do j = 1, nc - 2
          do i = 0, nf - 1
             s = 0.125d0 * (t1(i, j+1, k) - t1(i, j-1, k))
             t2(i, 2*j-2, k) = t1(i, j, k) - s
             t2(i, 2*j-1, k) = t1(i, j, k) + s
          end do
       end do
    end do
    do k = 1, nc - 2
       do j = 0, nf - 1
          do i = 0, nf - 1
             s = 0.125d0 * (t2(i, j, k+1) - t2(i, j, k-1))
             f(i, j, 2*k-2) = t2(i, j, k) - s
             f(i, j, 2*k-1) = t2(i, j, k) + s
          end do
       end do
    end do
  end subroutine refine_patch_quad

  pure subroutine get_patch6(a, o, c)
    real(dp), intent(in) :: a(LO:HI, LO:HI, LO:HI)
    integer, intent(in) :: o
    real(dp), intent(out) :: c(0:5, 0:5, 0:5)
    integer :: i0, j0, k0
    i0 = 4*iand(o, 1) - 1
    j0 = 4*iand(ishft(o, -1), 1) - 1
    k0 = 4*ishft(o, -2) - 1
    c = a(i0:i0+5, j0:j0+5, k0:k0+5)
  end subroutine get_patch6

  pure subroutine cm_spline5(d, w, slope)
    real(dp), intent(in) :: d
    real(dp), intent(out) :: w(0:4), slope(0:4)
    real(dp) :: lo_d, hi_d, d2
    lo_d = 0.5d0 - d
    hi_d = 0.5d0 + d
    d2 = d * d
    w(0) = lo_d**4 / 24.0d0
    w(1) = 19.0d0/96.0d0 - (11.0d0/24.0d0)*d + d2*(0.25d0 + d/6.0d0 - d2/6.0d0)
    w(2) = 115.0d0/192.0d0 - d2*(0.625d0 - 0.25d0*d2)
    w(3) = 19.0d0/96.0d0 + (11.0d0/24.0d0)*d + d2*(0.25d0 - d/6.0d0 - d2/6.0d0)
    w(4) = hi_d**4 / 24.0d0
    slope(0) = -lo_d**3 / 6.0d0
    slope(1) = -11.0d0/24.0d0 + d*(0.5d0 + 0.5d0*d - (2.0d0/3.0d0)*d2)
    slope(2) = d*(d2 - 1.25d0)
    slope(3) =  11.0d0/24.0d0 + d*(0.5d0 - 0.5d0*d - (2.0d0/3.0d0)*d2)
    slope(4) =  hi_d**3 / 6.0d0
  end subroutine cm_spline5

  pure subroutine interp_centre_patch8(c, f)
    real(dp), intent(in) :: c(0:7, 0:7, 0:7)
    real(dp), intent(out) :: f(0:7, 0:7, 0:7)
    real(dp) :: t1(0:7, 0:7, 0:7), t2(0:7, 0:7, 0:7), w(0:4)
    integer :: i, j, k, q, i0
    do k = 0, 7
       do j = 0, 7
          do i = 0, 7
             i0 = ishft(i, -1)
             w = ROW5(:, iand(i, 1))
             t1(i, j, k) = w(0)*c(i0,j,k) + w(1)*c(i0+1,j,k) + w(2)*c(i0+2,j,k) + w(3)*c(i0+3,j,k) + w(4)*c(i0+4,j,k)
          end do
       end do
    end do
    t2 = 0.0d0
    do k = 0, 7
       do j = 0, 7
          i0 = ishft(j, -1)
          w = ROW5(:, iand(j, 1))
          do q = 0, 4
             t2(:, j, k) = t2(:, j, k) + w(q)*t1(:, i0 + q, k)
          end do
       end do
    end do
    f = 0.0d0
    do k = 0, 7
       i0 = ishft(k, -1)
       w = ROW5(:, iand(k, 1))
       do q = 0, 4
          f(:, :, k) = f(:, :, k) + w(q)*t2(:, :, i0 + q)
       end do
    end do
  end subroutine interp_centre_patch8

  subroutine cm_restrict_mean_pad(M, lv, fine, coarse)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: fine(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: coarse(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b, p, o, i0, j0, k0, nq, info
    real(dp) :: m4(0:3, 0:3, 0:3)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), PL => M%lev(lv - 1), LPL => M%lev(lv)%pl)
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, nr * 64)
         call reserve_buf(M%rbuf, ns * 64)
         !$omp parallel do private(m4,i0) schedule(static) if(nr > 16)
         do i = 1, nr
            call mean_block_pad(fine(:,:,:,LPL%rb(i)), m4)
            i0 = (i - 1) * 64
            M%sbuf(i0 + 1 : i0 + 64) = reshape(m4, [64])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%r0, r0=LPL%s0, len_fix=64, rq=rq, nq=nq)
      end if
      !$omp parallel do private(p,o,m4,i0,j0,k0) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         p = CL%par(b)
         if (p < 0) cycle
         o = int(iand(CL%key(b), 7_int64))
         call mean_block_pad(fine(:,:,:,b), m4)
         i0 = 4*iand(o, 1)
         j0 = 4*iand(ishft(o, -1), 1)
         k0 = 4*ishft(o, -2)
         coarse(i0:i0+3, j0:j0+3, k0:k0+3, p) = m4
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         do i = 1, ns
            p = LPL%sb(i)
            o = LPL%sd(i)
            i0 = (i - 1) * 64
            m4 = reshape(M%rbuf(i0 + 1 : i0 + 64), [4, 4, 4])
            coarse(4*iand(o,1):4*iand(o,1)+3, &
                   4*iand(ishft(o,-1),1):4*iand(ishft(o,-1),1)+3, &
                   4*ishft(o,-2):4*ishft(o,-2)+3, p) = m4
         end do
      end if
    end associate
  end subroutine cm_restrict_mean_pad

  subroutine cm_restrict_centre_pad(M, lv, fine, coarse)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: fine(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: coarse(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b, p, o, i0, j0, k0, nq, info
    real(dp) :: m4(0:3, 0:3, 0:3)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, nr * 64)
         call reserve_buf(M%rbuf, ns * 64)
         !$omp parallel do private(m4,i0) schedule(static) if(nr > 16)
         do i = 1, nr
            call centre_block_pad(fine(:,:,:,LPL%rb(i)), m4)
            i0 = (i - 1) * 64
            M%sbuf(i0 + 1 : i0 + 64) = reshape(m4, [64])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%r0, r0=LPL%s0, len_fix=64, rq=rq, nq=nq)
      end if
      !$omp parallel do private(p,o,m4,i0,j0,k0) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         p = CL%par(b)
         if (p < 0) cycle
         o = int(iand(CL%key(b), 7_int64))
         call centre_block_pad(fine(:,:,:,b), m4)
         i0 = 4*iand(o, 1)
         j0 = 4*iand(ishft(o, -1), 1)
         k0 = 4*ishft(o, -2)
         coarse(i0:i0+3, j0:j0+3, k0:k0+3, p) = m4
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         do i = 1, ns
            p = LPL%sb(i)
            o = LPL%sd(i)
            i0 = (i - 1) * 64
            m4 = reshape(M%rbuf(i0 + 1 : i0 + 64), [4, 4, 4])
            coarse(4*iand(o,1):4*iand(o,1)+3, &
                   4*iand(ishft(o,-1),1):4*iand(ishft(o,-1),1)+3, &
                   4*ishft(o,-2):4*ishft(o,-2)+3, p) = m4
         end do
      end if
    end associate
  end subroutine cm_restrict_centre_pad

  subroutine cm_restrict_mean_cell(M, lv, fine, coarse)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: fine(0:NB-1, 0:NB-1, 0:NB-1, *)
    real(dp), intent(inout) :: coarse(0:NB-1, 0:NB-1, 0:NB-1, *)
    integer :: ns, nr, i, b, p, o, i0, j0, k0, nq, info
    real(dp) :: m4(0:3, 0:3, 0:3)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, nr * 64)
         call reserve_buf(M%rbuf, ns * 64)
         !$omp parallel do private(m4,i0) schedule(static) if(nr > 16)
         do i = 1, nr
            call mean_block_cell(fine(:,:,:,LPL%rb(i)), m4)
            i0 = (i - 1) * 64
            M%sbuf(i0 + 1 : i0 + 64) = reshape(m4, [64])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%r0, r0=LPL%s0, len_fix=64, rq=rq, nq=nq)
      end if
      !$omp parallel do private(p,o,m4,i0,j0,k0) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         p = CL%par(b)
         if (p < 0) cycle
         o = int(iand(CL%key(b), 7_int64))
         call mean_block_cell(fine(:,:,:,b), m4)
         i0 = 4*iand(o, 1)
         j0 = 4*iand(ishft(o, -1), 1)
         k0 = 4*ishft(o, -2)
         coarse(i0:i0+3, j0:j0+3, k0:k0+3, p) = m4
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         do i = 1, ns
            p = LPL%sb(i)
            o = LPL%sd(i)
            i0 = (i - 1) * 64
            m4 = reshape(M%rbuf(i0 + 1 : i0 + 64), [4, 4, 4])
            coarse(4*iand(o,1):4*iand(o,1)+3, &
                   4*iand(ishft(o,-1),1):4*iand(ishft(o,-1),1)+3, &
                   4*ishft(o,-2):4*ishft(o,-2)+3, p) = m4
         end do
      end if
    end associate
  end subroutine cm_restrict_mean_cell

  subroutine cm_restrict_max_cell(M, lv, fine, coarse)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: fine(0:NB-1, 0:NB-1, 0:NB-1, *)
    real(dp), intent(inout) :: coarse(0:NB-1, 0:NB-1, 0:NB-1, *)
    integer :: ns, nr, i, b, p, o, i0, j0, k0, nq, info
    real(dp) :: m4(0:3, 0:3, 0:3)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, nr * 64)
         call reserve_buf(M%rbuf, ns * 64)
         !$omp parallel do private(m4,i0) schedule(static) if(nr > 16)
         do i = 1, nr
            call max_block_cell(fine(:,:,:,LPL%rb(i)), m4)
            i0 = (i - 1) * 64
            M%sbuf(i0 + 1 : i0 + 64) = reshape(m4, [64])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%r0, r0=LPL%s0, len_fix=64, rq=rq, nq=nq)
      end if
      !$omp parallel do private(p,o,m4,i0,j0,k0) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         p = CL%par(b)
         if (p < 0) cycle
         o = int(iand(CL%key(b), 7_int64))
         call max_block_cell(fine(:,:,:,b), m4)
         i0 = 4*iand(o, 1)
         j0 = 4*iand(ishft(o, -1), 1)
         k0 = 4*ishft(o, -2)
         coarse(i0:i0+3, j0:j0+3, k0:k0+3, p) = m4
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         do i = 1, ns
            p = LPL%sb(i)
            o = LPL%sd(i)
            i0 = (i - 1) * 64
            m4 = reshape(M%rbuf(i0 + 1 : i0 + 64), [4, 4, 4])
            coarse(4*iand(o,1):4*iand(o,1)+3, &
                   4*iand(ishft(o,-1),1):4*iand(ishft(o,-1),1)+3, &
                   4*ishft(o,-2):4*ishft(o,-2)+3, p) = m4
         end do
      end if
    end associate
  end subroutine cm_restrict_max_cell

  subroutine cm_border(M, lv, coarse, fine)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: coarse(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: fine(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b, pos, nq, info
    real(dp) :: c8(0:7, 0:7, 0:7), cflat(0:511)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      if (CL%n_open == 0) return
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, LPL%so(ns, 1))
         call reserve_buf(M%rbuf, LPL%ro(nr, 1))
         !$omp parallel do private(c8,pos) schedule(static) if(ns > 16)
         do i = 1, ns
            if (LPL%so(i, 1) == LPL%so(i - 1, 1)) cycle
            call get_patch8(coarse(:,:,:,LPL%sb(i)), LPL%sd(i), c8)
            pos = LPL%so(i - 1, 1)
            M%sbuf(pos + 1 : pos + PATCH8) = reshape(c8, [PATCH8])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%s0, LPL%so(:, 1), LPL%r0, LPL%ro(:, 1), 0, rq, nq)
      end if
      !$omp parallel do private(c8,cflat) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         if (CL%par(b) < 0 .or. .not. CL%open(b)) cycle
         call get_patch8(coarse(:,:,:,CL%par(b)), int(iand(CL%key(b), 7_int64)), c8)
         cflat = reshape(c8, [512])
         call border_in_block(CL, b, cflat, fine(:,:,:,b))
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         !$omp parallel do private(pos,cflat) schedule(static) if(nr > 16)
         do i = 1, nr
            if (LPL%ro(i, 1) == LPL%ro(i - 1, 1)) cycle
            pos = LPL%ro(i - 1, 1)
            cflat = M%rbuf(pos + 1 : pos + PATCH8)
            call border_in_block(CL, LPL%rb(i), cflat, fine(:,:,:,LPL%rb(i)))
         end do
         !$omp end parallel do
      end if
    end associate
  end subroutine cm_border

  subroutine cm_border_back(M, lv, fine, coarse, fac)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: fine(LO:HI, LO:HI, LO:HI, *), fac
    real(dp), intent(inout) :: coarse(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b0, b, p, pos, nq, info
    real(dp) :: cflat(0:511), c8(0:7, 0:7, 0:7)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      if (CL%n_open == 0) return
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, LPL%ro(nr, 1))
         call reserve_buf(M%rbuf, LPL%so(ns, 1))
         !$omp parallel do private(cflat,pos) schedule(static) if(nr > 16)
         do i = 1, nr
            if (LPL%ro(i, 1) == LPL%ro(i - 1, 1)) cycle
            call border_out_block(CL, LPL%rb(i), fine(:,:,:,LPL%rb(i)), fac, cflat)
            pos = LPL%ro(i - 1, 1)
            M%sbuf(pos + 1 : pos + PATCH8) = cflat
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%r0, LPL%ro(:, 1), LPL%s0, LPL%so(:, 1), 0, rq, nq)
      end if
      ! Children sharing a parent are consecutive because keys are Morton-sorted
      !$omp parallel do private(p,b,cflat,c8) schedule(static) if(CL%nb >= 16)
      do b0 = 1, CL%nb
         p = CL%par(b0)
         if (p < 0) cycle
         if (b0 > 1) then
            if (CL%par(b0 - 1) == p) cycle
         end if
         b = b0
         do while (b <= CL%nb)
            if (CL%par(b) /= p) exit
            if (CL%open(b)) then
               call border_out_block(CL, b, fine(:,:,:,b), fac, cflat)
               c8 = reshape(cflat, [8, 8, 8])
               call add_patch8(coarse(:,:,:,p), int(iand(CL%key(b), 7_int64)), c8)
            end if
            b = b + 1
         end do
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         do i = 1, ns
            if (LPL%so(i, 1) == LPL%so(i - 1, 1)) cycle
            pos = LPL%so(i - 1, 1)
            c8 = reshape(M%rbuf(pos + 1 : pos + PATCH8), [8, 8, 8])
            call add_patch8(coarse(:,:,:,LPL%sb(i)), LPL%sd(i), c8)
         end do
      end if
    end associate
  end subroutine cm_border_back

  subroutine cm_border_sum(M, lv, fine, coarse, fac)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: fine(LO:HI, LO:HI, LO:HI, *), fac
    real(dp), intent(inout) :: coarse(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b0, b, p, pos, nq, info
    real(dp) :: cflat(0:511), c8(0:7, 0:7, 0:7)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      if (CL%n_open == 0) return
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, LPL%ro(nr, 1))
         call reserve_buf(M%rbuf, LPL%so(ns, 1))
         !$omp parallel do private(cflat,pos) schedule(static) if(nr > 16)
         do i = 1, nr
            if (LPL%ro(i, 1) == LPL%ro(i - 1, 1)) cycle
            call border_out_block_mode(CL, LPL%rb(i), fine(:,:,:,LPL%rb(i)), fac, .true., cflat)
            pos = LPL%ro(i - 1, 1)
            M%sbuf(pos + 1 : pos + PATCH8) = cflat
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%r0, LPL%ro(:, 1), LPL%s0, LPL%so(:, 1), 0, rq, nq)
      end if
      !$omp parallel do private(p,b,cflat,c8) schedule(static) if(CL%nb >= 16)
      do b0 = 1, CL%nb
         p = CL%par(b0)
         if (p < 0) cycle
         if (b0 > 1) then
            if (CL%par(b0 - 1) == p) cycle
         end if
         b = b0
         do while (b <= CL%nb)
            if (CL%par(b) /= p) exit
            if (CL%open(b)) then
               call border_out_block_mode(CL, b, fine(:,:,:,b), fac, .true., cflat)
               c8 = reshape(cflat, [8, 8, 8])
               call add_patch8(coarse(:,:,:,p), int(iand(CL%key(b), 7_int64)), c8)
            end if
            b = b + 1
         end do
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         do i = 1, ns
            if (LPL%so(i, 1) == LPL%so(i - 1, 1)) cycle
            pos = LPL%so(i - 1, 1)
            c8 = reshape(M%rbuf(pos + 1 : pos + PATCH8), [8, 8, 8])
            call add_patch8(coarse(:,:,:,LPL%sb(i)), LPL%sd(i), c8)
         end do
      end if
    end associate
  end subroutine cm_border_sum

  subroutine cm_restrict_inside(M, lv, fine, coarse)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: fine(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: coarse(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b, p, o, i0, j0, k0, nq, info
    real(dp) :: m4(0:3, 0:3, 0:3)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, nr * 64)
         call reserve_buf(M%rbuf, ns * 64)
         !$omp parallel do private(m4,i0) schedule(static) if(nr > 16)
         do i = 1, nr
            call centre_block_pad_inside(fine(:,:,:,LPL%rb(i)), m4)
            i0 = (i - 1) * 64
            M%sbuf(i0 + 1 : i0 + 64) = reshape(m4, [64])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%r0, r0=LPL%s0, len_fix=64, rq=rq, nq=nq)
      end if
      !$omp parallel do private(p,o,m4,i0,j0,k0) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         p = CL%par(b)
         if (p < 0) cycle
         o = int(iand(CL%key(b), 7_int64))
         call centre_block_pad_inside(fine(:,:,:,b), m4)
         i0 = 4*iand(o, 1)
         j0 = 4*iand(ishft(o, -1), 1)
         k0 = 4*ishft(o, -2)
         coarse(i0:i0+3, j0:j0+3, k0:k0+3, p) = m4
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         do i = 1, ns
            p = LPL%sb(i)
            o = LPL%sd(i)
            i0 = (i - 1) * 64
            m4 = reshape(M%rbuf(i0 + 1 : i0 + 64), [4, 4, 4])
            coarse(4*iand(o,1):4*iand(o,1)+3, &
                   4*iand(ishft(o,-1),1):4*iand(ishft(o,-1),1)+3, &
                   4*ishft(o,-2):4*ishft(o,-2)+3, p) = m4
         end do
      end if
    end associate
  end subroutine cm_restrict_inside

  subroutine cm_stencil(M, lv, a, c, out)
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: a(LO:HI, LO:HI, LO:HI, *), c(0:2)
    real(dp), intent(inout) :: out(LO:HI, LO:HI, LO:HI, *)
    real(dp) :: c0, c1, c2
    real(dp) :: t0(LO:HI, LO:HI, LO:HI), t1(LO:HI, LO:HI, LO:HI)
    integer :: b, i, j, k

    c0 = c(0) + 2.0d0*c(1) + 6.0d0*c(2)
    c1 = -c(1) - 4.0d0*c(2)
    c2 = c(2)
    associate(L => M%lev(lv))
      !$omp parallel do private(t0,t1,k,j,i) schedule(static) if(L%nb >= 16)
      do b = 1, L%nb
         t0 = a(:,:,:,b)
         do k = LO, HI
            do j = LO, HI
               do i = 0, NB - 1
                  t1(i,j,k) = c0*t0(i,j,k) + c1*(t0(i-1,j,k) + t0(i+1,j,k)) + c2*(t0(i-2,j,k) + t0(i+2,j,k))
               end do
            end do
         end do
         do k = LO, HI
            do j = 0, NB - 1
               do i = 0, NB - 1
                  t0(i,j,k) = c0*t1(i,j,k) + c1*(t1(i,j-1,k) + t1(i,j+1,k)) + c2*(t1(i,j-2,k) + t1(i,j+2,k))
               end do
            end do
         end do
         do k = 0, NB - 1
            do j = 0, NB - 1
               do i = 0, NB - 1
                  t1(i,j,k) = c0*t0(i,j,k) + c1*(t0(i,j,k-1) + t0(i,j,k+1)) + c2*(t0(i,j,k-2) + t0(i,j,k+2))
               end do
            end do
         end do
         out(0:NB-1, 0:NB-1, 0:NB-1, b) = t1(0:NB-1, 0:NB-1, 0:NB-1)
      end do
      !$omp end parallel do
    end associate
  end subroutine cm_stencil

  subroutine copy_open_ghosts(L, b, f, dst)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b
    real(dp), intent(in) :: f(LO:HI, LO:HI, LO:HI)
    real(dp), intent(inout) :: dst(LO:HI, LO:HI, LO:HI)
    integer :: d, lb(3), lenb(3), shb(3)
    do d = 0, 26
       if (L%nbr(d, b) /= -1) cycle
       call region_box(d, NG, lb, lenb, shb)
       dst(lb(1):lb(1)+lenb(1)-1, lb(2):lb(2)+lenb(2)-1, lb(3):lb(3)+lenb(3)-1) = &
            f(lb(1):lb(1)+lenb(1)-1, lb(2):lb(2)+lenb(2)-1, lb(3):lb(3)+lenb(3)-1)
    end do
  end subroutine copy_open_ghosts

  subroutine cm_fill_centre(M, lv, a, coarse, mode)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv, mode
    real(dp), intent(inout) :: a(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(in), optional :: coarse(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b, pos, nq, info
    real(dp) :: c8(0:7, 0:7, 0:7), f12(LO:HI, LO:HI, LO:HI)
    integer, allocatable :: rq(:)

    call cm_exchange(M, lv, a, mode)
    if (.not. present(coarse)) return
    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      if (CL%n_open == 0) return
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, LPL%so(ns, 1))
         call reserve_buf(M%rbuf, LPL%ro(nr, 1))
         !$omp parallel do private(c8,pos) schedule(static) if(ns > 16)
         do i = 1, ns
            if (LPL%so(i, 1) == LPL%so(i - 1, 1)) cycle
            call get_patch8(coarse(:,:,:,LPL%sb(i)), LPL%sd(i), c8)
            pos = LPL%so(i - 1, 1)
            M%sbuf(pos + 1 : pos + PATCH8) = reshape(c8, [PATCH8])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%s0, LPL%so(:, 1), LPL%r0, LPL%ro(:, 1), 0, rq, nq)
      end if
      !$omp parallel do private(c8,f12) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         if (CL%par(b) < 0 .or. .not. CL%open(b)) cycle
         call get_patch8(coarse(:,:,:,CL%par(b)), int(iand(CL%key(b), 7_int64)), c8)
         call interp_centre_ghosts_patch8(c8, f12)
         call copy_open_ghosts(CL, b, f12, a(:,:,:,b))
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         !$omp parallel do private(pos,c8,f12) schedule(static) if(nr > 16)
         do i = 1, nr
            if (LPL%ro(i, 1) == LPL%ro(i - 1, 1)) cycle
            pos = LPL%ro(i - 1, 1)
            c8 = reshape(M%rbuf(pos + 1 : pos + PATCH8), [8, 8, 8])
            call interp_centre_ghosts_patch8(c8, f12)
            call copy_open_ghosts(CL, LPL%rb(i), f12, a(:,:,:,LPL%rb(i)))
         end do
         !$omp end parallel do
      end if
    end associate
  end subroutine cm_fill_centre

  subroutine cm_fill_mg_ghosts(M, lv, a, coarse, mode)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv, mode
    real(dp), intent(inout) :: a(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(in), optional :: coarse(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b, pos, nq, info
    real(dp) :: c8(0:7, 0:7, 0:7), f12(LO:HI, LO:HI, LO:HI)
    integer, allocatable :: rq(:)

    call cm_exchange(M, lv, a, mode)
    if (.not. present(coarse)) return
    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      if (CL%n_open == 0) return
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, LPL%so(ns, 1))
         call reserve_buf(M%rbuf, LPL%ro(nr, 1))
         !$omp parallel do private(c8,pos) schedule(static) if(ns > 16)
         do i = 1, ns
            if (LPL%so(i, 1) == LPL%so(i - 1, 1)) cycle
            call get_patch8(coarse(:,:,:,LPL%sb(i)), LPL%sd(i), c8)
            pos = LPL%so(i - 1, 1)
            M%sbuf(pos + 1 : pos + PATCH8) = reshape(c8, [PATCH8])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%s0, LPL%so(:, 1), LPL%r0, LPL%ro(:, 1), 0, rq, nq)
      end if
      !$omp parallel do private(c8,f12) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         if (CL%par(b) < 0 .or. .not. CL%open(b)) cycle
         call get_patch8(coarse(:,:,:,CL%par(b)), int(iand(CL%key(b), 7_int64)), c8)
         call refine_patch_quad(8, c8, f12)
         call copy_open_ghosts(CL, b, f12, a(:,:,:,b))
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         !$omp parallel do private(pos,c8,f12) schedule(static) if(nr > 16)
         do i = 1, nr
            if (LPL%ro(i, 1) == LPL%ro(i - 1, 1)) cycle
            pos = LPL%ro(i - 1, 1)
            c8 = reshape(M%rbuf(pos + 1 : pos + PATCH8), [8, 8, 8])
            call refine_patch_quad(8, c8, f12)
            call copy_open_ghosts(CL, LPL%rb(i), f12, a(:,:,:,LPL%rb(i)))
         end do
         !$omp end parallel do
      end if
    end associate
  end subroutine cm_fill_mg_ghosts

  subroutine cm_prolong_add(M, lv, coarse, fine)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: coarse(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: fine(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b, pos, nq, info
    real(dp) :: c6(0:5, 0:5, 0:5), f8(0:7, 0:7, 0:7)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, ns * 216)
         call reserve_buf(M%rbuf, nr * 216)
         !$omp parallel do private(c6,pos) schedule(static) if(ns > 16)
         do i = 1, ns
            call get_patch6(coarse(:,:,:,LPL%sb(i)), LPL%sd(i), c6)
            pos = (i - 1) * 216
            M%sbuf(pos + 1 : pos + 216) = reshape(c6, [216])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%s0, r0=LPL%r0, len_fix=216, rq=rq, nq=nq)
      end if
      !$omp parallel do private(c6,f8) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         if (CL%par(b) < 0) cycle
         call get_patch6(coarse(:,:,:,CL%par(b)), int(iand(CL%key(b), 7_int64)), c6)
         call refine_patch_quad(6, c6, f8)
         fine(0:NB-1, 0:NB-1, 0:NB-1, b) = fine(0:NB-1, 0:NB-1, 0:NB-1, b) + f8
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         !$omp parallel do private(pos,c6,f8) schedule(static) if(nr > 16)
         do i = 1, nr
            pos = (i - 1) * 216
            c6 = reshape(M%rbuf(pos + 1 : pos + 216), [6, 6, 6])
            call refine_patch_quad(6, c6, f8)
            fine(0:NB-1, 0:NB-1, 0:NB-1, LPL%rb(i)) = fine(0:NB-1, 0:NB-1, 0:NB-1, LPL%rb(i)) + f8
         end do
         !$omp end parallel do
      end if
    end associate
  end subroutine cm_prolong_add

  subroutine cm_interpolate_centre_add(M, lv, coarse, fine)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: coarse(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: fine(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b, pos, nq, info
    real(dp) :: c8(0:7, 0:7, 0:7), f8(0:7, 0:7, 0:7)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, ns * PATCH8)
         call reserve_buf(M%rbuf, nr * PATCH8)
         !$omp parallel do private(c8,pos) schedule(static) if(ns > 16)
         do i = 1, ns
            call get_patch8(coarse(:,:,:,LPL%sb(i)), LPL%sd(i), c8)
            pos = (i - 1) * PATCH8
            M%sbuf(pos + 1 : pos + PATCH8) = reshape(c8, [PATCH8])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%s0, r0=LPL%r0, len_fix=PATCH8, rq=rq, nq=nq)
      end if
      !$omp parallel do private(c8,f8) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         if (CL%par(b) < 0) cycle
         call get_patch8(coarse(:,:,:,CL%par(b)), int(iand(CL%key(b), 7_int64)), c8)
         call interp_centre_patch8(c8, f8)
         fine(0:NB-1, 0:NB-1, 0:NB-1, b) = fine(0:NB-1, 0:NB-1, 0:NB-1, b) + f8
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         !$omp parallel do private(pos,c8,f8) schedule(static) if(nr > 16)
         do i = 1, nr
            pos = (i - 1) * PATCH8
            c8 = reshape(M%rbuf(pos + 1 : pos + PATCH8), [8, 8, 8])
            call interp_centre_patch8(c8, f8)
            fine(0:NB-1, 0:NB-1, 0:NB-1, LPL%rb(i)) = fine(0:NB-1, 0:NB-1, 0:NB-1, LPL%rb(i)) + f8
         end do
         !$omp end parallel do
      end if
    end associate
  end subroutine cm_interpolate_centre_add

  subroutine fill_ghosts_centre(M, a, filt)
    type(fine_mesh_t), intent(inout) :: M
    type(level_pad_t), intent(inout) :: a(MAX_LEV)
    real(dp), intent(in), optional :: filt(0:2)
    integer :: lv, nblk
    real(dp), allocatable :: from_buf(:,:,:,:)

    do lv = M%base, M%top
       if (lv == M%base) then
          call cm_exchange(M, lv, a(lv)%a, CM_A2)
       else if (present(filt) .and. M%lev(lv)%n_open > 0) then
          nblk = max(M%lev(lv - 1)%nb, 1)
          allocate(from_buf(LO:HI, LO:HI, LO:HI, nblk))
          from_buf = a(lv - 1)%a
          call cm_stencil(M, lv - 1, from_buf, filt, from_buf)
          call cm_exchange(M, lv - 1, from_buf, CM_A2)
          call cm_fill_centre(M, lv, a(lv)%a, from_buf, CM_A2)
          deallocate(from_buf)
       else
          call cm_fill_centre(M, lv, a(lv)%a, a(lv - 1)%a, CM_A2)
       end if
    end do
  end subroutine fill_ghosts_centre

  subroutine fill_all_centre(M, a)
    type(fine_mesh_t), intent(inout) :: M
    type(level_pad_t), intent(inout) :: a(MAX_LEV)
    integer :: lv
    do lv = M%top, M%base + 1, -1
       call cm_restrict_centre_pad(M, lv, a(lv)%a, a(lv - 1)%a)
    end do
    call fill_ghosts_centre(M, a)
  end subroutine fill_all_centre

  subroutine cm_add_flat(M, lv, coarse, fine)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: coarse(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: fine(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, j, k, b, pos, nq, info
    real(dp) :: c4(0:3, 0:3, 0:3)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, ns * 64)
         call reserve_buf(M%rbuf, nr * 64)
         !$omp parallel do private(c4,pos) schedule(static) if(ns > 16)
         do i = 1, ns
            call get_patch4(coarse(:,:,:,LPL%sb(i)), LPL%sd(i), c4)
            pos = (i - 1) * 64
            M%sbuf(pos + 1 : pos + 64) = reshape(c4, [64])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%s0, r0=LPL%r0, len_fix=64, rq=rq, nq=nq)
      end if
      !$omp parallel do private(c4,k,j,i) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         if (CL%par(b) < 0) cycle
         call get_patch4(coarse(:,:,:,CL%par(b)), int(iand(CL%key(b), 7_int64)), c4)
         do k = 0, NB - 1
            do j = 0, NB - 1
               do i = 0, NB - 1
                  fine(i, j, k, b) = fine(i, j, k, b) + c4(ishft(i,-1), ishft(j,-1), ishft(k,-1))
               end do
            end do
         end do
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         !$omp parallel do private(pos,c4,b,k,j,i) schedule(static) if(nr > 16)
         do i = 1, nr
            pos = (i - 1) * 64
            c4 = reshape(M%rbuf(pos + 1 : pos + 64), [4, 4, 4])
            b = LPL%rb(i)
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do pos = 0, NB - 1
                     fine(pos, j, k, b) = fine(pos, j, k, b) + c4(ishft(pos,-1), ishft(j,-1), ishft(k,-1))
                  end do
               end do
            end do
         end do
         !$omp end parallel do
      end if
    end associate
  end subroutine cm_add_flat

  subroutine cm_interpolate_centre(M, lv, coarse, fine)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: coarse(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: fine(LO:HI, LO:HI, LO:HI, *)
    integer :: ns, nr, i, b, pos, nq, info
    real(dp) :: c8(0:7, 0:7, 0:7), f8(0:7, 0:7, 0:7)
    integer, allocatable :: rq(:)

    associate(CL => M%lev(lv), LPL => M%lev(lv)%pl)
      ns = LPL%s0(LPL%n)
      nr = LPL%r0(LPL%n)
      if (LPL%n > 0) then
         allocate(rq(max(2*LPL%n, 1)))
         call reserve_buf(M%sbuf, ns * PATCH8)
         call reserve_buf(M%rbuf, nr * PATCH8)
         !$omp parallel do private(c8,pos) schedule(static) if(ns > 16)
         do i = 1, ns
            call get_patch8(coarse(:,:,:,LPL%sb(i)), LPL%sd(i), c8)
            pos = (i - 1) * PATCH8
            M%sbuf(pos + 1 : pos + PATCH8) = reshape(c8, [PATCH8])
         end do
         !$omp end parallel do
         call msg_start(M, LPL, LPL%s0, r0=LPL%r0, len_fix=PATCH8, rq=rq, nq=nq)
      end if
      !$omp parallel do private(c8,f8) schedule(static) if(CL%nb >= 16)
      do b = 1, CL%nb
         if (CL%par(b) < 0) cycle
         call get_patch8(coarse(:,:,:,CL%par(b)), int(iand(CL%key(b), 7_int64)), c8)
         call interp_centre_patch8(c8, f8)
         fine(0:NB-1, 0:NB-1, 0:NB-1, b) = f8
      end do
      !$omp end parallel do
      if (LPL%n > 0) then
#ifndef WITHOUTMPI
         if (nq > 0) call MPI_WAITALL(nq, rq, MPI_STATUSES_IGNORE, info)
#endif
         deallocate(rq)
         !$omp parallel do private(pos,c8,f8) schedule(static) if(nr > 16)
         do i = 1, nr
            pos = (i - 1) * PATCH8
            c8 = reshape(M%rbuf(pos + 1 : pos + PATCH8), [8, 8, 8])
            call interp_centre_patch8(c8, f8)
            fine(0:NB-1, 0:NB-1, 0:NB-1, LPL%rb(i)) = f8
         end do
         !$omp end parallel do
      end if
    end associate
  end subroutine cm_interpolate_centre

  ! ================================================================
  ! Operator application: y = L x (strictly symmetric / v-Hermitian)
  ! ================================================================
  subroutine plain_block(x, y)
    real(dp), intent(in) :: x(LO:HI, LO:HI, LO:HI)
    real(dp), intent(inout) :: y(LO:HI, LO:HI, LO:HI)
    integer :: i, j, k, n
    real(dp) :: f(0:NB-1)
    ! x-axis
    do k = 0, NB - 1
       do j = 0, NB - 1
          do n = 0, NB - 1
             f(n) = 27.0d0*(x(n,j,k) - x(n-1,j,k)) - (x(n+1,j,k) - x(n-2,j,k))
             y(n-2,j,k) = y(n-2,j,k) + f(n)
             y(n-1,j,k) = y(n-1,j,k) - 27.0d0*f(n)
             y(n,  j,k) = y(n,  j,k) + 27.0d0*f(n)
             y(n+1,j,k) = y(n+1,j,k) - f(n)
          end do
       end do
    end do
    ! y-axis
    do k = 0, NB - 1
       do i = 0, NB - 1
          do n = 0, NB - 1
             f(n) = 27.0d0*(x(i,n,k) - x(i,n-1,k)) - (x(i,n+1,k) - x(i,n-2,k))
             y(i,n-2,k) = y(i,n-2,k) + f(n)
             y(i,n-1,k) = y(i,n-1,k) - 27.0d0*f(n)
             y(i,n,  k) = y(i,n,  k) + 27.0d0*f(n)
             y(i,n+1,k) = y(i,n+1,k) - f(n)
          end do
       end do
    end do
    ! z-axis
    do j = 0, NB - 1
       do i = 0, NB - 1
          do n = 0, NB - 1
             f(n) = 27.0d0*(x(i,j,n) - x(i,j,n-1)) - (x(i,j,n+1) - x(i,j,n-2))
             y(i,j,n-2) = y(i,j,n-2) + f(n)
             y(i,j,n-1) = y(i,j,n-1) - 27.0d0*f(n)
             y(i,j,n  ) = y(i,j,n  ) + 27.0d0*f(n)
             y(i,j,n+1) = y(i,j,n+1) - f(n)
          end do
       end do
    end do
  end subroutine plain_block

  subroutine border_block_op(BB, x, y)
    type(border_block_t), intent(in) :: BB
    real(dp), intent(in) :: x(LO:HI, LO:HI, LO:HI)
    real(dp), intent(inout) :: y(LO:HI, LO:HI, LO:HI)
    integer :: a, n, u, v, m, kind_id, c_lo, c_hi, idx
    real(dp) :: f, g_val, r(0:5)

    ! x-axis (a=0): u=y, v=z
    do v = 0, NB - 1
       do u = 0, NB - 1
          do n = 0, NB
             kind_id = BB%kind(n, 2*ishft(v, -2) + ishft(u, -2), 0)
             if (kind_id == R_NONE) cycle
             r = ROW_C(:, kind_id)
             c_lo = 0; if (n == 0) c_lo = 1
             c_hi = 5; if (n == NB) c_hi = 4
             g_val = 0.0d0
             do m = c_lo, c_hi
                idx = n + m - 3
                g_val = g_val + r(m) * x(idx, u, v)
             end do
             f = BB%w(n, u, v, 0) * g_val
             do m = c_lo, c_hi
                idx = n + m - 3
                y(idx, u, v) = y(idx, u, v) + r(m) * f
             end do
          end do
       end do
    end do
    ! y-axis (a=1): u=z, v=x
    do v = 0, NB - 1
       do u = 0, NB - 1
          do n = 0, NB
             kind_id = BB%kind(n, 2*ishft(v, -2) + ishft(u, -2), 1)
             if (kind_id == R_NONE) cycle
             r = ROW_C(:, kind_id)
             c_lo = 0; if (n == 0) c_lo = 1
             c_hi = 5; if (n == NB) c_hi = 4
             g_val = 0.0d0
             do m = c_lo, c_hi
                idx = n + m - 3
                g_val = g_val + r(m) * x(v, idx, u)
             end do
             f = BB%w(n, u, v, 1) * g_val
             do m = c_lo, c_hi
                idx = n + m - 3
                y(v, idx, u) = y(v, idx, u) + r(m) * f
             end do
          end do
       end do
    end do
    ! z-axis (a=2): u=x, v=y
    do v = 0, NB - 1
       do u = 0, NB - 1
          do n = 0, NB
             kind_id = BB%kind(n, 2*ishft(v, -2) + ishft(u, -2), 2)
             if (kind_id == R_NONE) cycle
             r = ROW_C(:, kind_id)
             c_lo = 0; if (n == 0) c_lo = 1
             c_hi = 5; if (n == NB) c_hi = 4
             g_val = 0.0d0
             do m = c_lo, c_hi
                idx = n + m - 3
                g_val = g_val + r(m) * x(u, v, idx)
             end do
             f = BB%w(n, u, v, 2) * g_val
             do m = c_lo, c_hi
                idx = n + m - 3
                y(u, v, idx) = y(u, v, idx) + r(m) * f
             end do
          end do
       end do
    end do
  end subroutine border_block_op

  subroutine fill_around_range(M, low, x)
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: low
    type(level_pad_t), intent(inout) :: x(MAX_LEV)
    integer :: lv, mode
    ! MUST use mean_block restriction (NOT centre_block) to match R_A0/R_A1!
    do lv = M%top, low + 1, -1
       call cm_restrict_mean_pad(M, lv, x(lv)%a, x(lv - 1)%a)
    end do
    do lv = low, M%top
       if (lv < M%top) then
          mode = CM_A2
       else
          mode = CM_F2
       end if
       call cm_exchange(M, lv, x(lv)%a, mode)
       if (lv > low) call cm_border(M, lv, x(lv - 1)%a, x(lv)%a)
    end do
  end subroutine fill_around_range

  subroutine fill_around(M, x)
    type(fine_mesh_t), intent(inout) :: M
    type(level_pad_t), intent(inout) :: x(MAX_LEV)
    call fill_around_range(M, M%base, x)
  end subroutine fill_around

  subroutine apply_l_level_blocks(L, nb_loc, x_lv, y_lv)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: nb_loc
    real(dp), intent(in) :: x_lv(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(inout) :: y_lv(LO:HI, LO:HI, LO:HI, nb_loc)
    integer :: b
    if (nb_loc <= 0) return
    !$omp parallel do schedule(dynamic,4) if(nb_loc >= 16)
    do b = 1, nb_loc
       y_lv(:,:,:,b) = 0.0d0
       if (L%at(b) == 0) then
          call plain_block(x_lv(:,:,:,b), y_lv(:,:,:,b))
       else
          call border_block_op(L%bb(L%at(b)), x_lv(:,:,:,b), y_lv(:,:,:,b))
       end if
    end do
    !$omp end parallel do
  end subroutine apply_l_level_blocks

  subroutine apply_l_level_cov_scale(L, nb_loc, y_lv)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: nb_loc
    real(dp), intent(inout) :: y_lv(LO:HI, LO:HI, LO:HI, nb_loc)
    integer :: b, i, j, k
    if (nb_loc <= 0) return
    !$omp parallel do private(k,j,i) schedule(static) if(nb_loc >= 16)
    do b = 1, nb_loc
       if (L%cv(b) /= 0_int64) then
          do k = 0, NB - 1
             do j = 0, NB - 1
                do i = 0, NB - 1
                   if (.not. is_leaf_cell(L%cv(b), i, j, k)) then
                      y_lv(i, j, k, b) = 0.25d0 * y_lv(i, j, k, b)
                   end if
                end do
             end do
          end do
       end if
    end do
    !$omp end parallel do
  end subroutine apply_l_level_cov_scale

  subroutine apply_l_level_vscale(L, nb_loc, c_fac, y_lv)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: nb_loc
    real(dp), intent(in) :: c_fac
    real(dp), intent(inout) :: y_lv(LO:HI, LO:HI, LO:HI, nb_loc)
    integer :: b, i, j, k
    if (nb_loc <= 0) return
    !$omp parallel do private(k,j,i) schedule(static) if(nb_loc >= 16)
    do b = 1, nb_loc
       if (L%at(b) == 0) then
          y_lv(0:NB-1, 0:NB-1, 0:NB-1, b) = c_fac * y_lv(0:NB-1, 0:NB-1, 0:NB-1, b)
       else
          do k = 0, NB - 1
             do j = 0, NB - 1
                do i = 0, NB - 1
                   y_lv(i, j, k, b) = (c_fac / L%bb(L%at(b))%v(i, j, k)) * y_lv(i, j, k, b)
                end do
             end do
          end do
       end if
    end do
    !$omp end parallel do
  end subroutine apply_l_level_vscale

  subroutine apply_l_range(M, low, near_mask, x, y)
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: low
    logical, intent(in), optional :: near_mask(:)
    type(level_pad_t), intent(inout) :: x(MAX_LEV), y(MAX_LEV)
    integer :: lv, mode, b
    real(dp) :: c_fac
    logical :: use_closed

    call fill_around_range(M, low, x)
    use_closed = (low == M%first_wave - 1 .and. M%first_wave > M%base)
    do lv = low, M%top
       associate(L => M%lev(lv))
         if (L%nb <= 0) cycle
         if (lv == low .and. use_closed .and. allocated(L%closed)) then
            !$omp parallel do schedule(dynamic,4) if(L%nb >= 16)
            do b = 1, L%nb
               y(lv)%a(:,:,:,b) = 0.0d0
               if (present(near_mask)) then
                  if (.not. near_mask(b)) cycle
               end if
               if (L%at(b) == 0) then
                  call plain_block(x(lv)%a(:,:,:,b), y(lv)%a(:,:,:,b))
               else
                  call border_block_op(L%closed(L%at(b)), x(lv)%a(:,:,:,b), y(lv)%a(:,:,:,b))
               end if
            end do
            !$omp end parallel do
         else
            call apply_l_level_blocks(L, L%nb, x(lv)%a, y(lv)%a)
         end if
       end associate
    end do
    ! Exact adjoint back-propagation
    do lv = M%top, low + 1, -1
       call cm_border_back(M, lv, y(lv)%a, y(lv - 1)%a, 0.5d0)
    end do
    do lv = low, M%top
       if (lv < M%top) then
          mode = CM_A2
       else
          mode = CM_F2
       end if
       call cm_fold(M, lv, y(lv)%a, mode)
    end do
    do lv = low, M%top
       c_fac = 1.0d0 / (576.0d0 * M%lev(lv)%h * M%lev(lv)%h)
       if (lv < M%top) then
          if (M%lev(lv)%nb > 0) then
             call apply_l_level_cov_scale(M%lev(lv), M%lev(lv)%nb, y(lv)%a)
          end if
          call cm_add_flat(M, lv + 1, y(lv)%a, y(lv + 1)%a)
       end if
       if (M%lev(lv)%nb > 0) then
          call apply_l_level_vscale(M%lev(lv), M%lev(lv)%nb, c_fac, y(lv)%a)
       end if
    end do
  end subroutine apply_l_range

  subroutine apply_l(M, x, y)
    type(fine_mesh_t), intent(inout) :: M
    type(level_pad_t), intent(inout) :: x(MAX_LEV), y(MAX_LEV)
    call apply_l_range(M, M%base, x=x, y=y)
  end subroutine apply_l

  ! ================================================================
  ! Composite 4th-order Poisson solver (-L Phi = src) & 5-pt SMBH gravity
  ! ================================================================
  subroutine mesh_integrals_cell(M, arr, only_coarse, out2)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    type(level_cell_t), intent(in) :: arr(MAX_LEV)
    logical, intent(in) :: only_coarse
    real(dp), intent(out) :: out2(2)
    real(dp) :: s1, s2, b1, b2, vol, wv, val, box3, g(2)
    integer :: lv, b, i, j, k, info

    s1 = 0.0d0; s2 = 0.0d0
    do lv = M%base, M%top
       associate(L => M%lev(lv))
         vol = L%h**3
         do b = 1, L%nb
            b1 = 0.0d0; b2 = 0.0d0
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                     if (only_coarse) then
                        wv = 1.0d0
                     else
                        wv = cell_weight(L, b, i, j, k)
                     end if
                     val = arr(lv)%a(i, j, k, b)
                     b1 = b1 + wv * val
                     b2 = b2 + wv * val * val
                  end do
               end do
            end do
            s1 = s1 + vol * b1
            s2 = s2 + vol * b2
         end do
       end associate
    end do
    g = [s1, s2]
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(g, out2, 2, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
#else
    out2 = g
#endif
    box3 = M%boxlen_eff**3
    if (box3 > 0.0d0) out2 = out2 / box3
  end subroutine mesh_integrals_cell

  subroutine rb_relax_linear(L, f_lv, u_lv, color)
    type(fine_level_t), intent(in) :: L
    real(dp), intent(in) :: f_lv(0:NB-1, 0:NB-1, 0:NB-1, *)
    real(dp), intent(inout) :: u_lv(LO:HI, LO:HI, LO:HI, *)
    integer, intent(in) :: color
    real(dp) :: h2, inv6
    integer :: b, i, j, k, i0
    h2 = L%h * L%h
    inv6 = 1.0d0 / 6.0d0
    !$omp parallel do private(k,j,i0,i) schedule(static) if(L%nb >= 16)
    do b = 1, L%nb
       do k = 0, NB - 1
          do j = 0, NB - 1
             i0 = iand(j + k + color, 1)
             do i = i0, NB - 1, 2
                u_lv(i,j,k,b) = (u_lv(i-1,j,k,b) + u_lv(i+1,j,k,b) + &
                     u_lv(i,j-1,k,b) + u_lv(i,j+1,k,b) + &
                     u_lv(i,j,k-1,b) + u_lv(i,j,k+1,b) - h2 * f_lv(i,j,k,b)) * inv6
             end do
          end do
       end do
    end do
    !$omp end parallel do
  end subroutine rb_relax_linear

  subroutine poisson_vcycle_2nd(M, f_c, u_p, uo_c, e_p)
    type(fine_mesh_t), intent(inout) :: M
    type(level_cell_t), intent(inout) :: f_c(MAX_LEV), uo_c(MAX_LEV)
    type(level_pad_t), intent(inout) :: u_p(MAX_LEV), e_p(MAX_LEV)
    integer :: lv, s, color, n_c, mode_e
    real(dp) :: i2, b2, w_cheb, y_val
    type(level_cell_t) :: r_c(MAX_LEV)
    real(dp), allocatable :: a_buf(:,:,:,:,:)
    integer :: b, i, j, k

    call alloc_level_cell_range(M, M%mg_low, M%top, r_c)
    ! Downstroke
    do lv = M%top, M%mg_low + 1, -1
       do s = 0, 3
          call cm_exchange(M, lv, u_p(lv)%a, CM_F1)
          call rb_relax_linear(M%lev(lv), f_c(lv)%a, u_p(lv)%a, iand(s, 1))
       end do
       call cm_exchange(M, lv, u_p(lv)%a, CM_F1)
       i2 = 1.0d0 / (M%lev(lv)%h * M%lev(lv)%h)
       associate(L => M%lev(lv))
         !$omp parallel do private(k,j,i) schedule(static) if(L%nb >= 16)
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     r_c(lv)%a(i,j,k,b) = f_c(lv)%a(i,j,k,b) - ( &
                          u_p(lv)%a(i-1,j,k,b) + u_p(lv)%a(i+1,j,k,b) + &
                          u_p(lv)%a(i,j-1,k,b) + u_p(lv)%a(i,j+1,k,b) + &
                          u_p(lv)%a(i,j,k-1,b) + u_p(lv)%a(i,j,k+1,b) - &
                          6.0d0 * u_p(lv)%a(i,j,k,b)) * i2
                  end do
               end do
            end do
         end do
         !$omp end parallel do
       end associate
       call cm_restrict_mean_pad(M, lv, u_p(lv)%a, u_p(lv - 1)%a)
       call cm_restrict_mean_cell(M, lv, r_c(lv)%a, f_c(lv - 1)%a)
       call cm_exchange(M, lv - 1, u_p(lv - 1)%a, CM_F1)
       i2 = 1.0d0 / (M%lev(lv - 1)%h * M%lev(lv - 1)%h)
       associate(P => M%lev(lv - 1))
         !$omp parallel do private(k,j,i) schedule(static) if(P%nb >= 16)
         do b = 1, P%nb
            uo_c(lv - 1)%a(:,:,:,b) = u_p(lv - 1)%a(0:NB-1, 0:NB-1, 0:NB-1, b)
            if (P%cv(b) == 0_int64) cycle
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (is_leaf_cell(P%cv(b), i, j, k)) cycle
                     f_c(lv - 1)%a(i,j,k,b) = f_c(lv - 1)%a(i,j,k,b) + ( &
                          u_p(lv - 1)%a(i-1,j,k,b) + u_p(lv - 1)%a(i+1,j,k,b) + &
                          u_p(lv - 1)%a(i,j-1,k,b) + u_p(lv - 1)%a(i,j+1,k,b) + &
                          u_p(lv - 1)%a(i,j,k-1,b) + u_p(lv - 1)%a(i,j,k+1,b) - &
                          6.0d0 * u_p(lv - 1)%a(i,j,k,b)) * i2
                  end do
               end do
            end do
         end do
         !$omp end parallel do
       end associate
    end do
    call free_level_cell_range(M%mg_low, M%top, r_c)

    ! Coarsest solve: Chebyshev-accelerated red-black-red sweeps (exact CosmoLag)
    associate(L0 => M%lev(M%mg_low))
      n_c = L0%n
      b2 = ((2.0d0 + cos(TWOPI_DP / dble(n_c))) / 3.0d0)**4
      allocate(a_buf(LO:HI, LO:HI, LO:HI, max(L0%nb, 1), 0:1))
      a_buf = 0.0d0
      do color = 0, 1   ! 2 parts
         w_cheb = 1.0d0
         do s = 0, n_c / 2 - 1
            a_buf(:,:,:,:,iand(s,1)) = u_p(M%mg_low)%a
            do i = 0, 2
               call cm_exchange(M, M%mg_low, u_p(M%mg_low)%a, CM_F1)
               call rb_relax_linear(L0, f_c(M%mg_low)%a, u_p(M%mg_low)%a, iand(i, 1))
            end do
            if (s == 0) cycle
            if (s == 1) then
               w_cheb = 1.0d0 / (1.0d0 - 0.5d0 * b2)
            else
               w_cheb = 1.0d0 / (1.0d0 - 0.25d0 * w_cheb * b2)
            end if
            do b = 1, L0%nb
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        y_val = a_buf(i,j,k,b,iand(1-s,1))
                        u_p(M%mg_low)%a(i,j,k,b) = y_val + w_cheb * (u_p(M%mg_low)%a(i,j,k,b) - y_val)
                     end do
                  end do
               end do
            end do
         end do
      end do
      deallocate(a_buf)
    end associate

    ! Upstroke
    do lv = M%mg_low + 1, M%top
       associate(P => M%lev(lv - 1), CL => M%lev(lv))
         do b = 1, P%nb
            e_p(lv - 1)%a(0:NB-1, 0:NB-1, 0:NB-1, b) = &
                 u_p(lv - 1)%a(0:NB-1, 0:NB-1, 0:NB-1, b) - uo_c(lv - 1)%a(:,:,:,b)
         end do
         if (CL%n_open > 0) then; mode_e = CM_A2; else; mode_e = CM_A1; end if
         if (lv > M%mg_low + 1) then
            call cm_fill_mg_ghosts(M, lv - 1, e_p(lv - 1)%a, e_p(lv - 2)%a, mode_e)
         else
            call cm_fill_mg_ghosts(M, lv - 1, e_p(lv - 1)%a, mode=mode_e)
         end if
         call cm_prolong_add(M, lv, e_p(lv - 1)%a, u_p(lv)%a)
         if (CL%n_open > 0) then
            call cm_exchange(M, lv - 1, u_p(lv - 1)%a, CM_A2)
            call cm_fill_mg_ghosts(M, lv, u_p(lv)%a, u_p(lv - 1)%a, CM_F1)
         end if
       end associate
       do s = 0, 3
          call cm_exchange(M, lv, u_p(lv)%a, CM_F1)
          call rb_relax_linear(M%lev(lv), f_c(lv)%a, u_p(lv)%a, iand(s, 1))
       end do
    end do
  end subroutine poisson_vcycle_2nd

  subroutine mesh_solve_l_poisson(M, src_c, phi_p, name, rc)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    type(level_cell_t), intent(in) :: src_c(MAX_LEV)
    type(level_pad_t), intent(inout) :: phi_p(MAX_LEV)
    character(len=*), intent(in) :: name
    integer, intent(out) :: rc
    type(level_pad_t) :: y_p(MAX_LEV), u_p(MAX_LEV), e_p(MAX_LEV), d_p(MAX_LEV)
    type(level_cell_t) :: f_c(MAX_LEV), uo_c(MAX_LEV)
    real(dp) :: s2(2), r2(2), size_n, left_n, ratio, noise, mid_e, half_e, last_r, fac_t
    integer :: turn, most, lv, b, i, j, k
    real(dp), parameter :: tol = 1.0d-6

    most = 200
    rc = 0
    call alloc_level_pad_range(M, M%base, M%top, y_p)
    call alloc_level_pad_range(M, M%base, M%top, d_p)
    call alloc_level_pad_range(M, M%mg_low, M%top, u_p)
    call alloc_level_pad_range(M, M%mg_low, M%top, e_p)
    call alloc_level_cell_range(M, M%mg_low, M%top, f_c)
    call alloc_level_cell_range(M, M%mg_low, M%top, uo_c)

    call mesh_integrals_cell(M, src_c, .false., s2)
    noise = 1.0d-13 * sqrt(max(s2(2), 0.0d0))
    size_n = 0.0d0; left_n = 0.0d0; ratio = 0.0d0
    mid_e = 0.5d0 * (POIS_MOST + POIS_LEAST)
    half_e = 0.5d0 * (POIS_MOST - POIS_LEAST)

    turn = 0
    do
       if (turn > 0) call apply_l(M, phi_p, y_p)
       do lv = M%base, M%top
          associate(L => M%lev(lv))
            !$omp parallel do private(k,j,i) schedule(static) if(L%nb >= 16)
            do b = 1, L%nb
               if (turn == 0) phi_p(lv)%a(:,:,:,b) = 0.0d0
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        if (is_leaf_cell(L%cv(b), i, j, k)) then
                           f_c(lv)%a(i,j,k,b) = src_c(lv)%a(i,j,k,b) - s2(1) + y_p(lv)%a(i,j,k,b)
                        else
                           f_c(lv)%a(i,j,k,b) = 0.0d0
                        end if
                     end do
                  end do
               end do
            end do
            !$omp end parallel do
          end associate
       end do
       call mesh_integrals_cell(M, f_c, .false., r2)
       left_n = sqrt(max(r2(2), 0.0d0))
       if (turn == 0) size_n = left_n
       if (left_n <= tol * size_n .or. left_n <= noise) exit
       if (turn == most) then
          rc = -1
          exit
       end if
       call mesh_integrals_cell(M, f_c, .true., r2)
       if (sqrt(max(0.0d0, r2(2) - r2(1) * r2(1))) <= noise) exit
       do lv = M%mg_low, M%top
          u_p(lv)%a = 0.0d0
       end do
       do lv = M%base, M%top
          associate(L => M%lev(lv))
            do b = 1, L%nb
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        if (is_leaf_cell(L%cv(b), i, j, k)) then
                           f_c(lv)%a(i,j,k,b) = f_c(lv)%a(i,j,k,b) - r2(1)
                        end if
                     end do
                  end do
               end do
            end do
          end associate
       end do
       do lv = M%top, M%mg_low + 1, -1
          call cm_restrict_mean_cell(M, lv, f_c(lv)%a, f_c(lv - 1)%a)
       end do
       call poisson_vcycle_2nd(M, f_c, u_p, uo_c, e_p)
       last_r = ratio
       if (turn == 0) then; fac_t = 1.0d0; else; fac_t = 2.0d0; end if
       ratio = 1.0d0 / (fac_t * mid_e / half_e - last_r)
       do lv = M%base, M%top
          associate(L => M%lev(lv))
            !$omp parallel do schedule(static) if(L%nb >= 16)
            do b = 1, L%nb
               d_p(lv)%a(:,:,:,b) = ratio * (last_r * d_p(lv)%a(:,:,:,b) + (fac_t / half_e) * u_p(lv)%a(:,:,:,b))
               phi_p(lv)%a(:,:,:,b) = phi_p(lv)%a(:,:,:,b) + d_p(lv)%a(:,:,:,b)
            end do
            !$omp end parallel do
          end associate
       end do
       turn = turn + 1
    end do

    if (rc /= 0 .and. M%me == 0) then
       write(*,'(A,A,A,I0,A,ES10.3,A,ES8.1)') 'WARNING fdm_fine_wave: Poisson for ', &
            trim(name), ' did not converge (cycles=', turn, ' rel_res=', &
            left_n / max(size_n, 1.0d-300), ' tol=', tol
    end if

    do lv = M%base, M%top
       f_c(lv)%a = phi_p(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, :)
    end do
    call mesh_integrals_cell(M, f_c, .false., s2)
    do lv = M%base, M%top
       phi_p(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, :) = phi_p(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, :) - s2(1)
    end do
    call fill_all_centre(M, phi_p)

    call free_level_pad_range(M%base, M%top, y_p)
    call free_level_pad_range(M%base, M%top, d_p)
    call free_level_pad_range(M%mg_low, M%top, u_p)
    call free_level_pad_range(M%mg_low, M%top, e_p)
    call free_level_cell_range(M%mg_low, M%top, f_c)
    call free_level_cell_range(M%mg_low, M%top, uo_c)
  end subroutine mesh_solve_l_poisson

  subroutine put_cloud_5(a_blk, at_x, mass_val, inside)
    real(dp), intent(inout) :: a_blk(LO:HI, LO:HI, LO:HI)
    real(dp), intent(in) :: at_x(3), mass_val
    logical, intent(in) :: inside
    real(dp) :: w(0:4, 3), slp(0:4), fval
    integer :: c(3), lo_d(3), hi_d(3), d, i, j, k
    do d = 1, 3
       c(d) = floor(at_x(d) + 0.5d0)
       call cm_spline5(at_x(d) - dble(c(d)), w(:, d), slp)
       if (inside) then
          lo_d(d) = max(-2, -c(d))
          hi_d(d) = min(2, NB - 1 - c(d))
       else
          lo_d(d) = -2
          hi_d(d) = 2
       end if
    end do
    do k = lo_d(3), hi_d(3)
       do j = lo_d(2), hi_d(2)
          fval = mass_val * w(j + 2, 2) * w(k + 2, 3)
          do i = lo_d(1), hi_d(1)
             a_blk(c(1) + i, c(2) + j, c(3) + k) = a_blk(c(1) + i, c(2) + j, c(3) + k) + fval * w(i + 2, 1)
          end do
       end do
    end do
  end subroutine put_cloud_5

  subroutine find_point_finest_levels(M, npts, xpts, mpts, is_point, lv_last, go_last)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: npts
    real(dp), intent(in) :: xpts(3, npts), mpts(npts)
    logical, intent(in) :: is_point
    integer, intent(out) :: lv_last(npts)
    logical, intent(out) :: go_last(npts)
    integer, allocatable :: adv_loc(:), adv_glb(:), go_loc(:), go_glb(:)
    real(dp), allocatable :: cmass(:,:,:,:)
    integer :: ip, lv, b_xyz(3), c_xyz(3), g_xyz(3), b_idx, d, info
    real(dp) :: xw
    logical :: do_go

    allocate(adv_loc(npts), adv_glb(npts), go_loc(npts), go_glb(npts))
    lv_last = M%base
    go_last = is_point

    do lv = M%base, M%top
       associate(L => M%lev(lv))
         adv_loc = 0; go_loc = 0
         if (.not. is_point) then
            allocate(cmass(0:NB-1, 0:NB-1, 0:NB-1, max(L%nb, 1)))
            cmass = 0.0d0
            do ip = 1, npts
               if (lv_last(ip) /= lv) cycle
               do d = 1, 3
                  xw = modulo(xpts(d, ip), M%boxlen_eff)
                  g_xyz(d) = min(int(xw / L%h), L%n - 1)
                  b_xyz(d) = g_xyz(d) / NB
                  c_xyz(d) = modulo(g_xyz(d), NB)
               end do
               b_idx = find_key(L%key, L%nb, cm_key(b_xyz(1), b_xyz(2), b_xyz(3)))
               if (b_idx > 0) then
                  cmass(c_xyz(1), c_xyz(2), c_xyz(3), b_idx) = &
                       cmass(c_xyz(1), c_xyz(2), c_xyz(3), b_idx) + mpts(ip)
               end if
            end do
         end if
         do ip = 1, npts
            if (lv_last(ip) /= lv) cycle
            do d = 1, 3
               xw = modulo(xpts(d, ip), M%boxlen_eff)
               g_xyz(d) = min(int(xw / L%h), L%n - 1)
               b_xyz(d) = g_xyz(d) / NB
               c_xyz(d) = modulo(g_xyz(d), NB)
            end do
            b_idx = find_key(L%key, L%nb, cm_key(b_xyz(1), b_xyz(2), b_xyz(3)))
            if (b_idx > 0) then
               if (is_point) then
                  do_go = .true.
               else
                  do_go = (cmass(c_xyz(1), c_xyz(2), c_xyz(3), b_idx) > 3.5d0 * mpts(ip))
               end if
               if (do_go .and. lv < M%top .and. &
                   (.not. is_leaf_cell(L%cv(b_idx), c_xyz(1), c_xyz(2), c_xyz(3)))) then
                  adv_loc(ip) = 1
               else if (do_go) then
                  go_loc(ip) = 1
               end if
            end if
         end do
         if (allocated(cmass)) deallocate(cmass)
#ifndef WITHOUTMPI
         call MPI_ALLREDUCE(adv_loc, adv_glb, npts, MPI_INTEGER, MPI_MAX, M%comm, info)
         call MPI_ALLREDUCE(go_loc,  go_glb,  npts, MPI_INTEGER, MPI_MAX, M%comm, info)
#else
         adv_glb = adv_loc
         go_glb = go_loc
#endif
         do ip = 1, npts
            if (lv_last(ip) /= lv) cycle
            if (adv_glb(ip) == 1) then
               lv_last(ip) = lv + 1
            else
               go_last(ip) = (go_glb(ip) == 1)
            end if
         end do
       end associate
    end do
    deallocate(adv_loc, adv_glb, go_loc, go_glb)
  end subroutine find_point_finest_levels

  subroutine deposit_points_5(M, npts, xpts, mpts, lv_last, go_last, is_point, rho_c)
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: npts, lv_last(npts)
    real(dp), intent(in) :: xpts(3, npts), mpts(npts)
    logical, intent(in) :: go_last(npts), is_point
    type(level_cell_t), intent(inout) :: rho_c(MAX_LEV)
    type(level_pad_t) :: all_p(MAX_LEV), stay_p(MAX_LEV)
    integer :: lv, ip, b_xyz(3), g_xyz(3), bo_xyz(3), b_idx, b, d
    real(dp) :: xw(3), at_x(3), inv_h3, dist_p, box_h

    call alloc_level_pad_range(M, M%base, M%top, all_p)
    if (.not. is_point) call alloc_level_pad_range(M, M%base, M%top, stay_p)
    box_h = M%boxlen_eff

    do lv = M%base, M%top
       associate(L => M%lev(lv))
         inv_h3 = 1.0d0 / (L%h**3)
         ! Owning block deposits points active on level lv
         do ip = 1, npts
            if (lv_last(ip) < lv) cycle
            do d = 1, 3
               xw(d) = modulo(xpts(d, ip), box_h)
               g_xyz(d) = min(int(xw(d) / L%h), L%n - 1)
               b_xyz(d) = g_xyz(d) / NB
            end do
            b_idx = find_key(L%key, L%nb, cm_key(b_xyz(1), b_xyz(2), b_xyz(3)))
            if (b_idx > 0) then
               at_x(1) = xw(1) / L%h - 0.5d0 - dble(NB * b_xyz(1))
               at_x(2) = xw(2) / L%h - 0.5d0 - dble(NB * b_xyz(2))
               at_x(3) = xw(3) / L%h - 0.5d0 - dble(NB * b_xyz(3))
               call put_cloud_5(all_p(lv)%a(:,:,:,b_idx), at_x, mpts(ip) * inv_h3, .false.)
               if ((.not. is_point) .and. lv < M%top .and. lv_last(ip) == lv .and. (.not. go_last(ip))) then
                  call put_cloud_5(stay_p(lv)%a(:,:,:,b_idx), at_x, mpts(ip) * inv_h3, .false.)
               end if
            end if
         end do
         call cm_fold(M, lv, all_p(lv)%a, CM_A2)
         if ((.not. is_point) .and. lv < M%top) call cm_fold(M, lv, stay_p(lv)%a, CM_A2)
         ! Visitor clouds from uncovered lv-1 points with go==.true. spilling onto open border blocks of lv
         if (lv > M%base) then
            do ip = 1, npts
               if (lv_last(ip) /= lv - 1 .or. (.not. go_last(ip))) cycle
               do d = 1, 3
                  xw(d) = modulo(xpts(d, ip), box_h)
               end do
               do b = 1, L%nb
                  if (.not. L%open(b)) cycle
                  call cm_key_xyz(L%key(b), bo_xyz)
                  do d = 1, 3
                     dist_p = xw(d) - (dble(NB * bo_xyz(d)) + 0.5d0 * dble(NB)) * L%h
                     dist_p = dist_p - box_h * dnint(dist_p / box_h)
                     at_x(d) = dist_p / L%h + 0.5d0 * dble(NB) - 0.5d0
                  end do
                  if (maxval(abs(at_x - 3.5d0)) > 6.5d0) cycle
                  call put_cloud_5(all_p(lv)%a(:,:,:,b), at_x, mpts(ip) * inv_h3, .true.)
                  if ((.not. is_point) .and. lv < M%top) then
                     call put_cloud_5(stay_p(lv)%a(:,:,:,b), at_x, mpts(ip) * inv_h3, .true.)
                  end if
               end do
            end do
            if (.not. is_point) then
               call cm_exchange(M, lv - 1, stay_p(lv - 1)%a, CM_A2)
               call cm_stencil(M, lv - 1, stay_p(lv - 1)%a, CM_NARROW, stay_p(lv - 1)%a)
               call cm_exchange(M, lv - 1, stay_p(lv - 1)%a, CM_A2)
               call cm_interpolate_centre_add(M, lv, stay_p(lv - 1)%a, all_p(lv)%a)
               if (lv < M%top) call cm_interpolate_centre_add(M, lv, stay_p(lv - 1)%a, stay_p(lv)%a)
            end if
         end if
         rho_c(lv)%a(:,:,:,:) = all_p(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, :)
       end associate
    end do
    call free_level_pad_range(M%base, M%top, all_p)
    if (.not. is_point) call free_level_pad_range(M%base, M%top, stay_p)
  end subroutine deposit_points_5

  subroutine sample_phi_5(phi_blk, L, b, xpt, box_h, g_out, phi_out)
    real(dp), intent(in) :: phi_blk(LO:HI, LO:HI, LO:HI)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b
    real(dp), intent(in) :: xpt(3), box_h
    real(dp), intent(out) :: g_out(3), phi_out
    integer :: bo(3), c(3), a, i, j, k
    real(dp) :: w(0:4, 3), dw(0:4, 3), s(0:3), x_loc, t_v, dt_v, inv_h
    call cm_key_xyz(L%key(b), bo)
    do a = 1, 3
       x_loc = modulo(xpt(a), box_h) / L%h - 0.5d0 - dble(NB * bo(a))
       c(a) = floor(x_loc + 0.5d0)
       call cm_spline5(x_loc - dble(c(a)), w(:, a), dw(:, a))
    end do
    s = 0.0d0
    do k = 0, 4
       do j = 0, 4
          t_v = 0.0d0; dt_v = 0.0d0
          do i = 0, 4
             t_v  = t_v  + w(i, 1)  * phi_blk(c(1) - 2 + i, c(2) - 2 + j, c(3) - 2 + k)
             dt_v = dt_v + dw(i, 1) * phi_blk(c(1) - 2 + i, c(2) - 2 + j, c(3) - 2 + k)
          end do
          s(0) = s(0) + dt_v * w(j, 2)  * w(k, 3)
          s(1) = s(1) + t_v  * dw(j, 2) * w(k, 3)
          s(2) = s(2) + t_v  * w(j, 2)  * dw(k, 3)
          s(3) = s(3) + t_v  * w(j, 2)  * w(k, 3)
       end do
    end do
    inv_h = 1.0d0 / L%h
    g_out(1) = -inv_h * s(0)
    g_out(2) = -inv_h * s(1)
    g_out(3) = -inv_h * s(2)
    phi_out = s(3)
  end subroutine sample_phi_5

  pure function bh_ramp_factor(t_val, t_ramp) result(s)
    real(dp), intent(in) :: t_val, t_ramp
    real(dp) :: s, u
    if (t_ramp <= 0.0d0 .or. t_val >= t_ramp) then
       s = 1.0d0
    else if (t_val <= 0.0d0) then
       s = 0.0d0
    else
       u = t_val / t_ramp
       s = u * u * u * (10.0d0 + u * (-15.0d0 + 6.0d0 * u))
    end if
  end function bh_ramp_factor

  pure function ext_wall_pot_cell(b_xyz, i, j, k, h_lv, box_eff, v_top, r_in, r_out) result(v_out)
    integer, intent(in) :: b_xyz(3), i, j, k
    real(dp), intent(in) :: h_lv, box_eff, v_top, r_in, r_out
    real(dp) :: v_out, dx, dy, dz, r, u
    v_out = 0.0d0
    if (v_top <= 0.0d0 .or. r_out <= r_in) return
    dx = (dble(NB * b_xyz(1) + i) + 0.5d0) * h_lv - 0.5d0 * box_eff
    dy = (dble(NB * b_xyz(2) + j) + 0.5d0) * h_lv - 0.5d0 * box_eff
    dz = (dble(NB * b_xyz(3) + k) + 0.5d0) * h_lv - 0.5d0 * box_eff
    r = sqrt(dx*dx + dy*dy + dz*dz)
    if (r <= r_in) then
       v_out = 0.0d0
    else if (r >= r_out) then
       v_out = v_top
    else
       u = (r - r_in) / (r_out - r_in)
       v_out = v_top * u * u * u * (10.0d0 + u * (-15.0d0 + 6.0d0 * u))
    end if
  end function ext_wall_pot_cell

  subroutine compute_composite_forces_core(M, fourpi, npts, xpts, mpts, g_on_pts, rc, is_point, s_ramp_in)
    use amr_commons, only: cosmo
    use amr_parameters, only: fdm_ext_wall_v, fdm_ext_wall_rin, fdm_ext_wall_rout
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: fourpi
    integer, intent(in) :: npts
    real(dp), intent(in) :: xpts(3, max(npts, 1)), mpts(max(npts, 1))
    real(dp), intent(out) :: g_on_pts(3, max(npts, 1))
    integer, intent(out) :: rc
    logical, intent(in), optional :: is_point
    real(dp), intent(in), optional :: s_ramp_in
    type(level_cell_t) :: rho_c(MAX_LEV)
    type(level_pad_t) :: phi_w(MAX_LEV), phi_pt(MAX_LEV), t_p(MAX_LEV)
    integer, allocatable :: lv_last(:)
    logical, allocatable :: go_last(:)
    integer :: lv, b, i, j, k, ip, b_xyz(3), g_xyz(3), b_idx, d, rc_pt, info
    real(dp) :: g_loc(3), phi_s, xw, s_ramp, eww_loc, vbhw_loc, e_pair(2), e_pair_g(2), vol, wv, rv, v_ext
    real(dp), allocatable :: g_buf(:,:)
    logical :: pt_flag, use_ext

    pt_flag = .true.
    if (present(is_point)) pt_flag = is_point
    s_ramp = 1.0d0
    if (present(s_ramp_in)) s_ramp = s_ramp_in
    use_ext = (.not. cosmo) .and. (fdm_ext_wall_v > 0.0d0) .and. (fdm_ext_wall_rout > fdm_ext_wall_rin)

    rc = 0; rc_pt = 0
    if (npts > 0) g_on_pts(:, 1:npts) = 0.0d0
    call alloc_level_cell_range(M, M%base, M%top, rho_c)
    call alloc_level_pad_range(M, M%base, M%top, phi_w)

    ! 1. Wave potential: -L Phi_wave = fourpi * rho_wave
    do lv = M%base, M%top
       associate(L => M%lev(lv))
         if (lv < M%first_wave) then
            do b = 1, L%nb
               rho_c(lv)%a(:,:,:,b) = fourpi * max(L%psi_re(0:NB-1, 0:NB-1, 0:NB-1, b), 0.0d0)
            end do
         else
            do b = 1, L%nb
               rho_c(lv)%a(:,:,:,b) = fourpi * (L%psi_re(0:NB-1, 0:NB-1, 0:NB-1, b)**2 + &
                    L%psi_im(0:NB-1, 0:NB-1, 0:NB-1, b)**2)
            end do
         end if
       end associate
    end do
    call mesh_solve_l_poisson(M, rho_c, phi_w, 'the wave', rc)

    eww_loc = 0.0d0
    vbhw_loc = 0.0d0
    if (npts > 0 .and. rc == 0) then
       call alloc_level_pad_range(M, M%base, M%top, phi_pt)
       call alloc_level_pad_range(M, M%base, M%top, t_p)
       allocate(lv_last(npts), go_last(npts), g_buf(3, npts))
       call find_point_finest_levels(M, npts, xpts(:, 1:npts), mpts(1:npts), pt_flag, lv_last, go_last)
       ! 2. Point-mass (SMBH) or continuum particle potential with 5-cell B-spline + CM_SHARP deconvolution
       call deposit_points_5(M, npts, xpts(:, 1:npts), mpts(1:npts), lv_last, go_last, pt_flag, rho_c)
       do lv = M%base, M%top
          t_p(lv)%a = 0.0d0
          t_p(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, :) = rho_c(lv)%a
       end do
       call fill_ghosts_centre(M, t_p, CM_NARROW)
       do lv = M%base, M%top
          call cm_stencil(M, lv, t_p(lv)%a, CM_SHARP, t_p(lv)%a)
          rho_c(lv)%a = fourpi * t_p(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, :)
       end do
       call mesh_solve_l_poisson(M, rho_c, phi_pt, 'the particles', rc_pt)
       if (rc_pt /= 0) rc = rc_pt

       ! 3. Wave-on-point pull (excludes BH self-potential -> exact momentum symmetry)
       do lv = M%base, M%top
          t_p(lv)%a = phi_w(lv)%a
          call cm_stencil(M, lv, t_p(lv)%a, CM_SHARP, t_p(lv)%a)
       end do
       call fill_ghosts_centre(M, t_p, CM_WIDEN)
       g_buf = 0.0d0
       do ip = 1, npts
          lv = lv_last(ip)
          if (lv < M%base .or. lv > M%top) cycle
          associate(L => M%lev(lv))
            do d = 1, 3
               xw = modulo(xpts(d, ip), M%boxlen_eff)
               g_xyz(d) = min(int(xw / L%h), L%n - 1)
               b_xyz(d) = g_xyz(d) / NB
            end do
            b_idx = find_key(L%key, L%nb, cm_key(b_xyz(1), b_xyz(2), b_xyz(3)))
            if (b_idx > 0) then
               call sample_phi_5(t_p(lv)%a(:,:,:,b_idx), L, b_idx, xpts(:, ip), M%boxlen_eff, g_loc, phi_s)
               g_buf(:, ip) = g_loc
            end if
          end associate
       end do
#ifndef WITHOUTMPI
       call MPI_ALLREDUCE(g_buf, g_on_pts(:, 1:npts), 3 * npts, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
#else
       g_on_pts(:, 1:npts) = g_buf
#endif
       if (s_ramp /= 1.0d0) g_on_pts(:, 1:npts) = s_ramp * g_on_pts(:, 1:npts)
       do lv = M%base, M%top
          M%lev(lv)%phi = phi_w(lv)%a + s_ramp * phi_pt(lv)%a
          associate(L => M%lev(lv))
            vol = L%h**3
            do b = 1, L%nb
               if (use_ext) call cm_key_xyz(L%key(b), b_xyz)
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        v_ext = 0.0d0
                        if (use_ext) then
                           v_ext = ext_wall_pot_cell(b_xyz, i, j, k, L%h, M%boxlen_eff, &
                                fdm_ext_wall_v, fdm_ext_wall_rin, fdm_ext_wall_rout)
                           M%lev(lv)%phi(i,j,k,b) = M%lev(lv)%phi(i,j,k,b) + v_ext
                        end if
                        if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                        if (lv < M%first_wave) then
                           rv = max(L%psi_re(i,j,k,b), 0.0d0)
                        else
                           rv = L%psi_re(i,j,k,b)**2 + L%psi_im(i,j,k,b)**2
                        end if
                        wv = vol * cell_weight(L, b, i, j, k) * rv
                        eww_loc = eww_loc + 0.5d0 * wv * phi_w(lv)%a(i,j,k,b) + wv * v_ext
                        vbhw_loc = vbhw_loc + wv * phi_pt(lv)%a(i,j,k,b)
                     end do
                  end do
               end do
            end do
          end associate
       end do
       deallocate(lv_last, go_last, g_buf)
       call free_level_pad_range(M%base, M%top, phi_pt)
       call free_level_pad_range(M%base, M%top, t_p)
    else
       do lv = M%base, M%top
          M%lev(lv)%phi = phi_w(lv)%a
          associate(L => M%lev(lv))
            vol = L%h**3
            do b = 1, L%nb
               if (use_ext) call cm_key_xyz(L%key(b), b_xyz)
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        v_ext = 0.0d0
                        if (use_ext) then
                           v_ext = ext_wall_pot_cell(b_xyz, i, j, k, L%h, M%boxlen_eff, &
                                fdm_ext_wall_v, fdm_ext_wall_rin, fdm_ext_wall_rout)
                           M%lev(lv)%phi(i,j,k,b) = M%lev(lv)%phi(i,j,k,b) + v_ext
                        end if
                        if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                        if (lv < M%first_wave) then
                           rv = max(L%psi_re(i,j,k,b), 0.0d0)
                        else
                           rv = L%psi_re(i,j,k,b)**2 + L%psi_im(i,j,k,b)**2
                        end if
                        wv = vol * cell_weight(L, b, i, j, k) * rv
                        eww_loc = eww_loc + 0.5d0 * wv * phi_w(lv)%a(i,j,k,b) + wv * v_ext
                     end do
                  end do
               end do
            end do
          end associate
       end do
    end if
    e_pair = [eww_loc, vbhw_loc]
    e_pair_g = e_pair
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(e_pair, e_pair_g, 2, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
#endif
    g_epot_ww = e_pair_g(1)
    g_v_bhw = e_pair_g(2)
    g_epot_bhw = s_ramp * e_pair_g(2)
    call free_level_cell_range(M%base, M%top, rho_c)
    call free_level_pad_range(M%base, M%top, phi_w)
  end subroutine compute_composite_forces_core

  ! ================================================================
  ! Seam mass flux (8-pt Gauss-Legendre Chebyshev) & coarse Madelung fluid
  ! ================================================================
  pure function cross_time_of(m) result(t)
    integer, intent(in) :: m
    real(dp) :: t
    if (m < 4) then
       t = 0.5d0 * (1.0d0 - GAUSS_X(3 - m))
    else
       t = 0.5d0 * (1.0d0 + GAUSS_X(m - 4))
    end if
  end function cross_time_of

  pure function cross_weight_of(m) result(w)
    integer, intent(in) :: m
    real(dp) :: w
    if (m < 4) then
       w = 0.5d0 * GAUSS_W(3 - m)
    else
       w = 0.5d0 * GAUSS_W(m - 4)
    end if
  end function cross_weight_of

  subroutine crossing_free(X)
    type(crossing_t), intent(inout) :: X
    X%n = 0; X%terms = 0; X%has_edges = .false.
    if (allocated(X%r_lv)) deallocate(X%r_lv)
    if (allocated(X%r_b)) deallocate(X%r_b)
    if (allocated(X%r_a)) deallocate(X%r_a)
    if (allocated(X%r_n)) deallocate(X%r_n)
    if (allocated(X%r_q)) deallocate(X%r_q)
    if (allocated(X%term)) deallocate(X%term)
    if (allocated(X%bj)) deallocate(X%bj)
    if (allocated(X%covered)) deallocate(X%covered)
    if (allocated(X%part_c)) deallocate(X%part_c)
    if (allocated(X%part_f)) deallocate(X%part_f)
  end subroutine crossing_free

  subroutine crossing_init(M, R, terms, X)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: R
    integer, intent(in) :: terms
    type(crossing_t), intent(out) :: X
    integer :: pass, lv, b, a, n_idx, q_idx, kind_id, low, cnt, e_loc, e_glob
    integer :: i, j, k, info, m_t, m_out
    real(dp), allocatable :: bj_tmp(:)

    low = M%first_wave - 1
    do pass = 0, 1
       cnt = 0
       do lv = low, M%first_wave
          associate(L => M%lev(lv))
            do b = 1, L%nb
               if (L%at(b) == 0) cycle
               do a = 0, 2
                  do n_idx = 0, NB
                     do q_idx = 0, 3
                        kind_id = L%bb(L%at(b))%kind(n_idx, q_idx, a)
                        if (lv < M%first_wave) then
                           if (kind_id /= R_A0 .and. kind_id /= R_A1) cycle
                        else
                           if (kind_id < R_B0) cycle
                        end if
                        cnt = cnt + 1
                        if (pass == 1) then
                           X%r_lv(cnt) = lv
                           X%r_b(cnt) = b
                           X%r_a(cnt) = a
                           X%r_n(cnt) = n_idx
                           X%r_q(cnt) = q_idx
                        end if
                     end do
                  end do
               end do
            end do
          end associate
       end do
       if (pass == 0) then
          X%n = cnt
          allocate(X%r_lv(max(cnt, 1)), X%r_b(max(cnt, 1)), X%r_a(max(cnt, 1)))
          allocate(X%r_n(max(cnt, 1)), X%r_q(max(cnt, 1)))
       end if
    end do
    X%terms = terms
    allocate(X%term(0:15, 0:1, 0:max(terms - 1, 0), 0:1, max(X%n, 1)))
    X%term = 0.0d0

    allocate(X%part_c(LO:HI, LO:HI, LO:HI, max(M%lev(low)%nb, 1)))
    allocate(X%part_f(LO:HI, LO:HI, LO:HI, max(M%lev(M%first_wave)%nb, 1)))
    X%part_c = 0.0d0
    X%part_f = 0.0d0
    allocate(X%covered(LO:HI, LO:HI, LO:HI, max(M%lev(low)%nbb, 1)))
    X%covered = 0.0d0
    associate(LL => M%lev(low))
      do b = 1, LL%nb
         if (LL%cv(b) == 0_int64) cycle
         do k = LO, HI
            do j = LO, HI
               do i = LO, HI
                  if (cm_covered(LL%cv(b), i, j, k)) then
                     X%part_c(i, j, k, b) = 1.0d0
                  end if
               end do
            end do
         end do
         if (LL%at(b) > 0) X%covered(:,:,:,LL%at(b)) = X%part_c(:,:,:,b)
      end do
    end associate
    call cm_border(M, M%first_wave, X%part_c, X%part_f)
    e_loc = 0
    if (any(X%part_f /= 0.0d0)) e_loc = 1
    e_glob = e_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(e_loc, e_glob, 1, MPI_INTEGER, MPI_MAX, M%comm, info)
#endif
    X%has_edges = (e_glob /= 0)
    if (.not. X%has_edges) then
       deallocate(X%part_c, X%part_f)
    end if

    allocate(X%bj(0:max(terms - 1, 0), 0:CROSS_NT - 1))
    X%bj = 0.0d0
    do m_t = 0, CROSS_NT - 1
       X%r_t(m_t) = cross_time_of(m_t) * R
       call compute_bessel_j(X%r_t(m_t), bj_tmp, m_out)
       X%used(m_t) = m_out
       do i = 0, min(m_out, terms) - 1
          X%bj(i, m_t) = bj_tmp(i)
       end do
       deallocate(bj_tmp)
    end do
  end subroutine crossing_init

  subroutine crossing_add(M, X, x_arr, n_cheb, part_idx)
    type(fine_mesh_t), intent(inout) :: M
    type(crossing_t), intent(inout) :: X
    type(level_pad_t), intent(in) :: x_arr(MAX_LEV)
    integer, intent(in) :: n_cheb, part_idx
    integer :: low, b, ir, lv, a, n_idx, q_idx, kind_id, mc, at_idx, e, u, v, ci(0:2)
    logical :: is_coarse, beyond, has_own
    real(dp) :: cval, sval, osum

    low = M%first_wave - 1
    if (X%has_edges) then
       associate(LL => M%lev(low))
         X%part_c = 0.0d0
         X%part_f = 0.0d0
         do b = 1, LL%nb
            if (LL%cv(b) == 0_int64 .or. LL%at(b) == 0) cycle
            X%part_c(:,:,:,b) = X%covered(:,:,:,LL%at(b)) * x_arr(low)%a(:,:,:,b)
         end do
       end associate
       call cm_border(M, M%first_wave, X%part_c, X%part_f)
    end if

    !$omp parallel do private(lv,b,a,n_idx,q_idx,is_coarse,kind_id,mc,at_idx,beyond,cval,has_own,e,u,v,ci,sval,osum) schedule(static) if(X%n >= 32)
    do ir = 1, X%n
       lv = X%r_lv(ir); b = X%r_b(ir); a = X%r_a(ir); n_idx = X%r_n(ir); q_idx = X%r_q(ir)
       is_coarse = (lv < M%first_wave)
       kind_id = M%lev(lv)%bb(M%lev(lv)%at(b))%kind(n_idx, q_idx, a)
       X%term(:, :, n_cheb, part_idx, ir) = 0.0d0
       do mc = 0, 5
          cval = ROW_C(mc, kind_id)
          if (cval == 0.0d0) cycle
          at_idx = n_idx - 3 + mc
          if (at_idx < LO .or. at_idx > HI) cycle
          beyond = (.not. is_coarse) .and. (at_idx < 0 .or. at_idx >= NB)
          if (is_coarse) then
             has_own = (kind_id == R_A0 .and. mc < 2) .or. (kind_id == R_A1 .and. mc > 3)
          else
             has_own = (.not. beyond) .or. X%has_edges
          end if
          ci(a) = at_idx
          do e = 0, 15
             u = 4*iand(q_idx, 1) + iand(e, 3)
             v = 4*ishft(q_idx, -1) + ishft(e, -2)
             ci(modulo(a + 1, 3)) = u
             ci(modulo(a + 2, 3)) = v
             sval = x_arr(lv)%a(ci(0), ci(1), ci(2), b)
             X%term(e, 0, n_cheb, part_idx, ir) = X%term(e, 0, n_cheb, part_idx, ir) + cval * sval
             if (has_own) then
                if (beyond) then
                   osum = X%part_f(ci(0), ci(1), ci(2), b)
                else
                   osum = sval
                end if
                X%term(e, 1, n_cheb, part_idx, ir) = X%term(e, 1, n_cheb, part_idx, ir) + cval * osum
             end if
          end do
       end do
    end do
    !$omp end parallel do
  end subroutine crossing_add

  subroutine crossing_finish(M, hbar, dtau, X, gain_low)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar, dtau
    type(crossing_t), intent(inout) :: X
    real(dp), allocatable, intent(out) :: gain_low(:,:,:,:)
    real(dp), allocatable :: c_wt(:,:,:,:)   ! (0:1, 0:1, 0:terms-1, 0:CROSS_NT-1) -> [re/im, part, n, t]
    type(level_pad_t) :: out_p(MAX_LEV)
    integer :: low, terms, t_i, n_i, part_i, ir, ir0, lv, b, a, n_idx, q_idx, kind_id, giver
    integer :: e, u, v, ci(0:2)
    real(dp) :: sz, turn, f_fac, wt, g_arr(0:1, 0:1, 0:15), sum_e(0:15), cz

    low = M%first_wave - 1
    terms = X%terms
    call alloc_level_pad_range(M, low, M%first_wave, out_p)
    allocate(c_wt(0:1, 0:1, 0:max(terms - 1, 0), 0:CROSS_NT - 1))
    c_wt = 0.0d0
    do t_i = 0, CROSS_NT - 1
       do n_i = 0, terms - 1
          if (n_i < X%used(t_i)) then
             sz = merge(1.0d0, 2.0d0, n_i == 0) * X%bj(n_i, t_i)
          else
             sz = 0.0d0
          end if
          do part_i = 0, 1
             turn = -X%r_t(t_i) - 0.5d0 * PI_DP * dble(modulo(n_i + 3*part_i, 4))
             c_wt(0, part_i, n_i, t_i) = sz * cos(turn)
             c_wt(1, part_i, n_i, t_i) = sz * sin(turn)
          end do
       end do
    end do

    do ir0 = 1, X%n
       if (ir0 > 1) then
          if (X%r_b(ir0 - 1) == X%r_b(ir0) .and. X%r_lv(ir0 - 1) == X%r_lv(ir0)) cycle
       end if
       ir = ir0
       do while (ir <= X%n)
          if (X%r_b(ir) /= X%r_b(ir0) .or. X%r_lv(ir) /= X%r_lv(ir0)) exit
          lv = X%r_lv(ir); b = X%r_b(ir); a = X%r_a(ir); n_idx = X%r_n(ir); q_idx = X%r_q(ir)
          kind_id = M%lev(lv)%bb(M%lev(lv)%at(b))%kind(n_idx, q_idx, a)
          f_fac = hbar * M%lev(lv)%h / 576.0d0 * dtau
          if (kind_id == R_A0) then
             giver = n_idx - 1
          else if (kind_id == R_A1) then
             giver = n_idx
          else if (kind_id == R_B1 .or. kind_id == R_C1) then
             giver = NB
          else
             giver = -1
          end if
          sum_e = 0.0d0
          do t_i = 0, CROSS_NT - 1
             g_arr = 0.0d0
             wt = cross_weight_of(t_i)
             do part_i = 0, 1
                do n_i = 0, min(X%used(t_i), terms) - 1
                   do e = 0, 15
                      g_arr(0, 0, e) = g_arr(0, 0, e) + c_wt(0, part_i, n_i, t_i) * X%term(e, 0, n_i, part_i, ir)
                      g_arr(1, 0, e) = g_arr(1, 0, e) + c_wt(1, part_i, n_i, t_i) * X%term(e, 0, n_i, part_i, ir)
                      g_arr(0, 1, e) = g_arr(0, 1, e) + c_wt(0, part_i, n_i, t_i) * X%term(e, 1, n_i, part_i, ir)
                      g_arr(1, 1, e) = g_arr(1, 1, e) + c_wt(1, part_i, n_i, t_i) * X%term(e, 1, n_i, part_i, ir)
                   end do
                end do
             end do
             do e = 0, 15
                sum_e(e) = sum_e(e) + wt * (g_arr(0, 1, e)*g_arr(1, 0, e) - g_arr(1, 1, e)*g_arr(0, 0, e))
             end do
          end do
          ci(a) = giver
          do e = 0, 15
             u = 4*iand(q_idx, 1) + iand(e, 3)
             v = 4*ishft(q_idx, -1) + ishft(e, -2)
             ci(modulo(a + 1, 3)) = u
             ci(modulo(a + 2, 3)) = v
             cz = f_fac * M%lev(lv)%bb(M%lev(lv)%at(b))%w(n_idx, u, v, a) * sum_e(e)
             out_p(lv)%a(ci(0), ci(1), ci(2), b) = out_p(lv)%a(ci(0), ci(1), ci(2), b) + cz
          end do
          ir = ir + 1
       end do
    end do
    deallocate(c_wt)
    call cm_border_sum(M, M%first_wave, out_p(M%first_wave)%a, out_p(low)%a, 1.0d0)
    call cm_fold(M, low, out_p(low)%a, CM_F1)
    call move_alloc(out_p(low)%a, gain_low)
    if (allocated(out_p(M%first_wave)%a)) deallocate(out_p(M%first_wave)%a)
    call crossing_free(X)
  end subroutine crossing_finish

  subroutine mesh_drift_crossing(M, hbar, dtau, z_low_re, z_low_im, gain_low, terms_used)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar, dtau
    real(dp), intent(inout) :: z_low_re(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: z_low_im(LO:HI, LO:HI, LO:HI, *)
    real(dp), allocatable, intent(out) :: gain_low(:,:,:,:)
    integer, intent(out) :: terms_used
    integer :: low, terms, part, n, lv, b
    real(dp) :: h_top, top_eig, R, inv_top2, sz, turn, cr, ci
    real(dp), allocatable :: BJ(:)
    type(level_pad_t) :: now_a(MAX_LEV), y_a(MAX_LEV)
    type(level_cell_t) :: old_a(MAX_LEV), out_re(MAX_LEV), out_im(MAX_LEV)
    type(crossing_t) :: X

    low = M%first_wave - 1
    terms_used = 0
    h_top = M%lev(M%top)%h
    top_eig = TOP_BOUND / (h_top * h_top)
    R = 0.25d0 * hbar * dtau * top_eig
    inv_top2 = 2.0d0 / top_eig
    call compute_bessel_j(R, BJ, terms)
    terms_used = terms
    call crossing_init(M, R, terms, X)

    call alloc_level_pad_range(M, low, M%top, now_a)
    call alloc_level_pad_range(M, low, M%top, y_a)
    call alloc_level_cell_range(M, low, M%top, old_a)
    call alloc_level_cell_range(M, low, M%top, out_re)
    call alloc_level_cell_range(M, low, M%top, out_im)

    do part = 0, 1
       do n = 0, terms - 1
          sz = merge(1.0d0, 2.0d0, n == 0) * BJ(n)
          turn = -R - 0.5d0 * PI_DP * dble(modulo(n + 3*part, 4))
          cr = sz * cos(turn)
          ci = sz * sin(turn)
          if (n > 0) then
             call apply_l_range(M, low, M%near, now_a, y_a)
             call crossing_add(M, X, now_a, n - 1, part)
          end if
          do lv = low, M%top
             associate(L => M%lev(lv))
               if (L%nb <= 0) cycle
               if (lv == low) then
                  call drift_cheb_level_step_masked(L%nb, M%near, n, part, inv_top2, cr, ci, &
                       z_low_re, z_low_im, y_a(lv)%a, now_a(lv)%a, &
                       old_a(lv)%a, out_re(lv)%a, out_im(lv)%a)
               else
                  call drift_cheb_level_step(L%nb, n, part, inv_top2, cr, ci, &
                       L%psi_re, L%psi_im, y_a(lv)%a, now_a(lv)%a, &
                       old_a(lv)%a, out_re(lv)%a, out_im(lv)%a)
               end if
             end associate
          end do
       end do
       call fill_around_range(M, low, now_a)
       call crossing_add(M, X, now_a, terms - 1, part)
    end do

    do lv = low, M%top
       associate(L => M%lev(lv))
         if (L%nb <= 0) cycle
         if (lv == low) then
            do b = 1, L%nb
               z_low_re(0:NB-1,0:NB-1,0:NB-1,b) = out_re(lv)%a(:,:,:,b)
               z_low_im(0:NB-1,0:NB-1,0:NB-1,b) = out_im(lv)%a(:,:,:,b)
            end do
         else
            call drift_copy_level_out(L%nb, out_re(lv)%a, out_im(lv)%a, L%psi_re, L%psi_im)
         end if
       end associate
    end do

    deallocate(BJ)
    call free_level_pad_range(low, M%top, now_a)
    call free_level_pad_range(low, M%top, y_a)
    call free_level_cell_range(low, M%top, old_a)
    call free_level_cell_range(low, M%top, out_re)
    call free_level_cell_range(low, M%top, out_im)
    call crossing_finish(M, hbar, dtau, X, gain_low)
  end subroutine mesh_drift_crossing

  subroutine drift_cheb_level_step_masked(nb_loc, near_mask, n, part, inv_top2, cr, ci, &
       psi_re, psi_im, y_lv, now_lv, old_lv, out_re_lv, out_im_lv)
    integer, intent(in) :: nb_loc, n, part
    logical, intent(in) :: near_mask(:)
    real(dp), intent(in) :: inv_top2, cr, ci
    real(dp), intent(in) :: psi_re(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(in) :: psi_im(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(in) :: y_lv(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(inout) :: now_lv(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(inout) :: old_lv(0:NB-1, 0:NB-1, 0:NB-1, nb_loc)
    real(dp), intent(inout) :: out_re_lv(0:NB-1, 0:NB-1, 0:NB-1, nb_loc)
    real(dp), intent(inout) :: out_im_lv(0:NB-1, 0:NB-1, 0:NB-1, nb_loc)
    integer :: b, i, j, k
    real(dp) :: t_old, xt, v
    !$omp parallel do private(k,j,i,t_old,xt,v) schedule(static) if(nb_loc >= 16)
    do b = 1, nb_loc
       if (.not. near_mask(b)) cycle
       do k = 0, NB - 1
          do j = 0, NB - 1
             do i = 0, NB - 1
                t_old = now_lv(i, j, k, b)
                xt = inv_top2 * y_lv(i, j, k, b) - t_old
                if (n == 0) then
                   if (part == 0) then; v = psi_re(i, j, k, b); else; v = psi_im(i, j, k, b); end if
                else if (n == 1) then
                   v = xt
                else
                   v = 2.0d0 * xt - old_lv(i, j, k, b)
                end if
                old_lv(i, j, k, b) = t_old
                now_lv(i, j, k, b) = v
                out_re_lv(i, j, k, b) = out_re_lv(i, j, k, b) + cr * v
                out_im_lv(i, j, k, b) = out_im_lv(i, j, k, b) + ci * v
             end do
          end do
       end do
    end do
    !$omp end parallel do
  end subroutine drift_cheb_level_step_masked

  pure subroutine fluid_flow(M, hbar, flow)
    type(fine_mesh_t), intent(in) :: M
    real(dp), intent(in) :: hbar
    real(dp), intent(out) :: flow(0:2)
    flow(0) = TWOPI_DP * hbar * dble(M%turns(1)) / M%boxlen_eff
    flow(1) = TWOPI_DP * hbar * dble(M%turns(2)) / M%boxlen_eff
    flow(2) = TWOPI_DP * hbar * dble(M%turns(3)) / M%boxlen_eff
  end subroutine fluid_flow

  pure function fluid_link(hbar, flow, re_p, im_p, re_q, im_q, a, h) result(ds)
    real(dp), intent(in) :: hbar, flow(0:2), re_p, im_p, re_q, im_q, h
    integer, intent(in) :: a
    real(dp) :: ds
    ds = hbar * atan2(im_q*re_p - re_q*im_p, re_q*re_p + im_q*im_p) - flow(a) * h
  end function fluid_link

  pure function fluid_weno(far, near_v, next_v) result(val)
    real(dp), intent(in) :: far, near_v, next_v
    real(dp) :: val, b0, b1, t, w0, w1
    b0 = (near_v - far)**2 + FLUID_TINY
    b1 = (next_v - near_v)**2 + FLUID_TINY
    t = abs(b1 - b0)
    w0 = 1.0d0 + t / b0
    w1 = 2.0d0 * (1.0d0 + t / b1)
    val = (w0 * (1.5d0 * near_v - 0.5d0 * far) + w1 * 0.5d0 * (near_v + next_v)) / (w0 + w1)
  end function fluid_weno

  pure function fluid_upwind(up_v, c_v, next_v) result(val)
    real(dp), intent(in) :: up_v, c_v, next_v
    real(dp) :: val, fwd, back, q
    fwd = next_v - c_v
    back = c_v - up_v
    q = 0.375d0 * fwd + 0.125d0 * back
    if (fwd * back <= 0.0d0) then
       val = c_v
    else
       val = c_v + sign(min(abs(q), min(abs(fwd), abs(back))), q)
    end if
  end function fluid_upwind

  pure function beside_border(L, b, o) result(yes)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b, o
    logical :: yes
    integer :: e, d, a, bit_a
    yes = .false.
    do e = 1, 7
       d = 13
       do a = 0, 2
          if (btest(e, a)) then
             bit_a = merge(1, -1, btest(o, a))
             d = d + bit_a * STEP_D(a)
          end if
       end do
       if (L%nbr(d, b) == -1) then
          yes = .true.
          return
       end if
    end do
  end function beside_border

  subroutine fluid_wave(M, hbar, z_re, z_im)
    type(fine_mesh_t), intent(in) :: M
    real(dp), intent(in) :: hbar
    real(dp), intent(out) :: z_re(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(out) :: z_im(LO:HI, LO:HI, LO:HI, *)
    integer :: low, b, i, j, k, xyz(3)
    real(dp) :: amp, ph, turn_v, xw(3)

    low = max(M%base, M%first_wave - 1)
    associate(L => M%lev(low))
      do b = 1, L%nb
         z_re(:,:,:,b) = 0.0d0
         z_im(:,:,:,b) = 0.0d0
         if (allocated(M%near)) then
            if (.not. M%near(b)) cycle
         end if
         call cm_key_xyz(L%key(b), xyz)
         do k = 0, NB - 1
            xw(3) = (dble(NB*xyz(3) + k) + 0.5d0) * L%h / M%boxlen_eff
            do j = 0, NB - 1
               xw(2) = (dble(NB*xyz(2) + j) + 0.5d0) * L%h / M%boxlen_eff
               do i = 0, NB - 1
                  if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                  xw(1) = (dble(NB*xyz(1) + i) + 0.5d0) * L%h / M%boxlen_eff
                  turn_v = dble(M%turns(1))*xw(1) + dble(M%turns(2))*xw(2) + dble(M%turns(3))*xw(3)
                  amp = sqrt(max(L%psi_re(i,j,k,b), 0.0d0))
                  ph = L%psi_im(i,j,k,b) / hbar + TWOPI_DP * turn_v
                  z_re(i,j,k,b) = amp * cos(ph)
                  z_im(i,j,k,b) = amp * sin(ph)
               end do
            end do
         end do
      end do
    end associate
  end subroutine fluid_wave

  subroutine fluid_covered(M, z_re, z_im)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(inout) :: z_re(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: z_im(LO:HI, LO:HI, LO:HI, *)
    integer :: lv, low
    if (M%top < M%first_wave) return
    low = M%first_wave - 1
    do lv = M%top, M%first_wave + 1, -1
       call cm_restrict_centre_pad(M, lv, M%lev(lv)%psi_re, M%lev(lv - 1)%psi_re)
       call cm_restrict_centre_pad(M, lv, M%lev(lv)%psi_im, M%lev(lv - 1)%psi_im)
    end do
    call cm_restrict_centre_pad(M, M%first_wave, M%lev(M%first_wave)%psi_re, z_re)
    call cm_restrict_centre_pad(M, M%first_wave, M%lev(M%first_wave)%psi_im, z_im)
    call cm_exchange(M, low, z_re, CM_A2)
    call cm_exchange(M, low, z_im, CM_A2)
  end subroutine fluid_covered

  subroutine fluid_extend(M, hbar, z_re, z_im, known)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar
    real(dp), intent(in) :: z_re(LO:HI, LO:HI, LO:HI, *), z_im(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(out) :: known(LO:HI, LO:HI, LO:HI, *)
    integer :: low, b, i, j, k, turn, e, a, q(0:2), sgn
    logical :: is_new(0:NB-1, 0:NB-1, 0:NB-1)
    real(dp) :: got(0:NB-1, 0:NB-1, 0:NB-1), flow(0:2)

    low = M%first_wave - 1
    call fluid_flow(M, hbar, flow)
    associate(L => M%lev(low))
      do b = 1, L%nb
         known(:,:,:,b) = 0.0d0
         do k = 0, NB - 1
            do j = 0, NB - 1
               do i = 0, NB - 1
                  if (is_leaf_cell(L%cv(b), i, j, k)) known(i,j,k,b) = 1.0d0
               end do
            end do
         end do
      end do
      do turn = 1, 5
         call cm_exchange(M, low, known, CM_F1)
         call cm_exchange(M, low, L%psi_im, CM_F1)
         do b = 1, L%nb
            if (L%cv(b) == 0_int64) cycle
            is_new = .false.
            got = 0.0d0
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (known(i,j,k,b) /= 0.0d0) cycle
                     do e = 0, 5
                        a = ishft(e, -1)
                        sgn = merge(1, -1, btest(e, 0))
                        q = [i, j, k]
                        q(a) = q(a) + sgn
                        if (known(q(0), q(1), q(2), b) == 0.0d0) cycle
                        if (sgn == 1) then
                           got(i,j,k) = L%psi_im(q(0),q(1),q(2),b) - &
                                fluid_link(hbar, flow, z_re(i,j,k,b), z_im(i,j,k,b), &
                                z_re(q(0),q(1),q(2),b), z_im(q(0),q(1),q(2),b), a, L%h)
                        else
                           got(i,j,k) = L%psi_im(q(0),q(1),q(2),b) + &
                                fluid_link(hbar, flow, z_re(q(0),q(1),q(2),b), z_im(q(0),q(1),q(2),b), &
                                z_re(i,j,k,b), z_im(i,j,k,b), a, L%h)
                        end if
                        is_new(i,j,k) = .true.
                        exit
                     end do
                  end do
               end do
            end do
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (is_new(i,j,k)) then
                        L%psi_im(i,j,k,b) = got(i,j,k)
                        known(i,j,k,b) = 1.0d0
                     end if
                  end do
               end do
            end do
         end do
      end do
      call cm_exchange(M, low, known, CM_A2)
      call cm_exchange(M, low, L%psi_im, CM_A2)
    end associate
  end subroutine fluid_extend

  subroutine fluid_fill_state(M, has_z, z_re_a, z_im_a, z_re_b, z_im_b, t_frac, have_under, under0, under1)
    type(fine_mesh_t), intent(inout) :: M
    logical, intent(in) :: has_z, have_under
    real(dp), intent(in), optional :: z_re_a(LO:HI,LO:HI,LO:HI,*), z_im_a(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(in), optional :: z_re_b(LO:HI,LO:HI,LO:HI,*), z_im_b(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(in) :: t_frac
    real(dp), intent(in), optional :: under0(0:NB-1,0:NB-1,0:NB-1,*), under1(0:NB-1,0:NB-1,0:NB-1,*)
    integer :: top_f, low_f, lv, b, i, j, k, mode
    real(dp) :: ra, ia, rb, ib

    low_f = M%first_wave - 1
    top_f = min(M%top, low_f)
    do lv = top_f, M%base, -1
       if (lv == low_f .and. has_z) then
          associate(L => M%lev(lv))
            do b = 1, L%nb
               if (L%cv(b) == 0_int64) cycle
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        if (is_leaf_cell(L%cv(b), i, j, k)) cycle
                        ra = z_re_a(i,j,k,b); ia = z_im_a(i,j,k,b)
                        rb = z_re_b(i,j,k,b); ib = z_im_b(i,j,k,b)
                        L%psi_re(i,j,k,b) = (1.0d0 - t_frac)*(ra*ra + ia*ia) + t_frac*(rb*rb + ib*ib)
                        if (have_under) then
                           L%psi_im(i,j,k,b) = under0(i,j,k,b) + t_frac*under1(i,j,k,b)
                        end if
                     end do
                  end do
               end do
            end do
          end associate
       else if (lv < top_f) then
          call cm_restrict_inside(M, lv + 1, M%lev(lv + 1)%psi_re, M%lev(lv)%psi_re)
          call cm_restrict_inside(M, lv + 1, M%lev(lv + 1)%psi_im, M%lev(lv)%psi_im)
       end if
    end do
    do lv = M%base, top_f
       mode = merge(CM_A2, CM_F2, lv < top_f)
       if (lv > M%base) then
          call cm_fill_centre(M, lv, M%lev(lv)%psi_re, M%lev(lv - 1)%psi_re, mode)
          call cm_fill_centre(M, lv, M%lev(lv)%psi_im, M%lev(lv - 1)%psi_im, mode)
       else
          call cm_fill_centre(M, lv, M%lev(lv)%psi_re, mode=mode)
          call cm_fill_centre(M, lv, M%lev(lv)%psi_im, mode=mode)
       end if
    end do
  end subroutine fluid_fill_state

  pure function fluid_place_area(L, b, a, n_idx, u, v, below, above) result(area)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b, a, n_idx, u, v
    logical, intent(in) :: below, above
    real(dp) :: area, w_sum
    integer :: c(0:2), n_cells, ca
    c(modulo(a + 1, 3)) = u
    c(modulo(a + 2, 3)) = v
    w_sum = 0.0d0; n_cells = 0
    do ca = n_idx - 1, n_idx
       if ((ca < 0 .and. below) .or. (ca == NB .and. above)) cycle
       c(a) = ca
       w_sum = w_sum + border_share(L, b, c, modulo(a + 1, 3)) + border_share(L, b, c, modulo(a + 2, 3))
       n_cells = n_cells + 1
    end do
    if (n_cells > 0) then
       area = 1.0d0 + w_sum / dble(n_cells)
    else
       area = 1.0d0
    end if
  end function fluid_place_area

  subroutine fluid_take_lines(M, lv, b, a, v, hbar, flow, has_z, z_re_a, z_im_a, z_re_b, z_im_b, t_frac, r_ln, s_ln, cov_ln)
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: lv, b, a, v
    real(dp), intent(in) :: hbar, flow(0:2), t_frac
    logical, intent(in) :: has_z
    real(dp), intent(in), optional :: z_re_a(LO:HI,LO:HI,LO:HI,*), z_im_a(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(in), optional :: z_re_b(LO:HI,LO:HI,LO:HI,*), z_im_b(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(out) :: r_ln(0:NP-1, 0:NB-1), s_ln(0:NP-1, 0:NB-1)
    logical, intent(out) :: cov_ln(0:NP-1, 0:NB-1)
    integer :: i, u, m_i, c(0:2), p1(0:2), pm(0:2)
    real(dp) :: lnk_a, lnk_b

    associate(L => M%lev(lv))
      cov_ln = .false.
      p1(modulo(a + 2, 3)) = v
      do i = 0, NP - 1
         p1(a) = i - 2
         do u = 0, NB - 1
            p1(modulo(a + 1, 3)) = u
            s_ln(i, u) = L%psi_im(p1(0), p1(1), p1(2), b)
            r_ln(i, u) = max(L%psi_re(p1(0), p1(1), p1(2), b), FLUID_TINY)
         end do
      end do
      if (L%cv(b) == 0_int64) return
      c(modulo(a + 2, 3)) = v
      do i = 0, NP - 1
         c(a) = i - 2
         do u = 0, NB - 1
            c(modulo(a + 1, 3)) = u
            cov_ln(i, u) = cm_covered(L%cv(b), c(0), c(1), c(2))
         end do
      end do
      if (lv /= M%first_wave - 1 .or. .not. has_z) return
      do u = 0, NB - 1
         p1(modulo(a + 1, 3)) = u
         do i = 1, NP - 1
            if (.not. cov_ln(i, u) .or. cov_ln(i - 1, u)) cycle
            do m_i = i, min(i + 1, NP - 1)
               p1(a) = m_i - 3; pm = p1; pm(a) = m_i - 2
               lnk_a = fluid_link(hbar, flow, z_re_a(p1(0),p1(1),p1(2),b), z_im_a(p1(0),p1(1),p1(2),b), &
                    z_re_a(pm(0),pm(1),pm(2),b), z_im_a(pm(0),pm(1),pm(2),b), a, L%h)
               lnk_b = fluid_link(hbar, flow, z_re_b(p1(0),p1(1),p1(2),b), z_im_b(p1(0),p1(1),p1(2),b), &
                    z_re_b(pm(0),pm(1),pm(2),b), z_im_b(pm(0),pm(1),pm(2),b), a, L%h)
               s_ln(m_i, u) = s_ln(m_i - 1, u) + (1.0d0 - t_frac)*lnk_a + t_frac*lnk_b
            end do
         end do
         do i = NP - 2, 0, -1
            if (.not. cov_ln(i, u) .or. cov_ln(i + 1, u)) cycle
            do m_i = i, max(i - 1, 0), -1
               p1(a) = m_i - 2; pm = p1; pm(a) = m_i - 1
               lnk_a = fluid_link(hbar, flow, z_re_a(p1(0),p1(1),p1(2),b), z_im_a(p1(0),p1(1),p1(2),b), &
                    z_re_a(pm(0),pm(1),pm(2),b), z_im_a(pm(0),pm(1),pm(2),b), a, L%h)
               lnk_b = fluid_link(hbar, flow, z_re_b(p1(0),p1(1),p1(2),b), z_im_b(p1(0),p1(1),p1(2),b), &
                    z_re_b(pm(0),pm(1),pm(2),b), z_im_b(pm(0),pm(1),pm(2),b), a, L%h)
               s_ln(m_i, u) = s_ln(m_i + 1, u) - ((1.0d0 - t_frac)*lnk_a + t_frac*lnk_b)
            end do
         end do
      end do
    end associate
  end subroutine fluid_take_lines

  subroutine fluid_block_rates(M, lv, b, hbar, flow, has_z, z_re_a, z_im_a, z_re_b, z_im_b, t_frac, y_blk, ds_blk)
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: lv, b
    real(dp), intent(in) :: hbar, flow(0:2), t_frac
    logical, intent(in) :: has_z
    real(dp), intent(in), optional :: z_re_a(LO:HI,LO:HI,LO:HI,*), z_im_a(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(in), optional :: z_re_b(LO:HI,LO:HI,LO:HI,*), z_im_b(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(out) :: y_blk(LO:HI, LO:HI, LO:HI), ds_blk(0:NB-1, 0:NB-1, 0:NB-1)
    real(dp) :: sq(0:NB-1, 0:NB-1, 0:NB-1), bend(0:NB-1, 0:NB-1, 0:NB-1)
    real(dp) :: r_ln(0:NP-1, 0:NB-1), s_ln(0:NP-1, 0:NB-1), q_ln(0:NP-1, 0:NB-1)
    real(dp) :: g_ln(0:NP-1, 0:NB-1), jf(0:NB, 0:NB-1), ff(0:NB, 0:NB-1)
    logical :: cov_ln(0:NP-1, 0:NB-1), plain_ln(0:NB, 0:NB-1)
    logical :: near_b, below, above
    real(dp) :: h_lv, qp_fac, spd, lft, rgt, cc, rv, tv, r1, r2, lo_g, hi_g, w_b, area
    integer :: a, v, i, u, n_i, m_i, s_i, mc, ci(0:2), cm(0:2)

    associate(L => M%lev(lv))
      h_lv = L%h
      qp_fac = 0.5d0 * hbar * hbar / (h_lv * h_lv)
      near_b = (L%at(b) > 0)
      y_blk = 0.0d0
      sq = 0.0d0
      bend = 0.0d0
      do a = 0, 2
         below = open_side_d(L, b, 13, a, 0)
         above = open_side_d(L, b, 13, a, 1)
         do v = 0, NB - 1
            call fluid_take_lines(M, lv, b, a, v, hbar, flow, has_z, z_re_a, z_im_a, z_re_b, z_im_b, t_frac, r_ln, s_ln, cov_ln)
            q_ln = sqrt(r_ln)
            g_ln = 0.0d0
            do m_i = 1, NP - 1
               do u = 0, NB - 1
                  g_ln(m_i, u) = (s_ln(m_i, u) - s_ln(m_i - 1, u)) / h_lv + flow(a)
               end do
            end do
            do n_i = 0, NB
               m_i = n_i + 2
               do u = 0, NB - 1
                  spd = (26.0d0*g_ln(m_i, u) - g_ln(m_i - 1, u) - g_ln(m_i + 1, u)) / 24.0d0
                  lft = fluid_upwind(r_ln(m_i - 2, u), r_ln(m_i - 1, u), r_ln(m_i, u))
                  rgt = fluid_upwind(r_ln(m_i + 1, u), r_ln(m_i, u), r_ln(m_i - 1, u))
                  if (spd > 0.0d0) then
                     jf(n_i, u) = spd * lft
                  else
                     jf(n_i, u) = spd * rgt
                  end if
               end do
            end do
            if (.not. near_b) then
               ff = jf
               do n_i = 0, NB - 1
                  do u = 0, NB - 1
                     cc = (jf(n_i, u) - jf(n_i + 1, u)) / 24.0d0
                     ff(n_i, u) = ff(n_i, u) + cc
                     ff(n_i + 1, u) = ff(n_i + 1, u) - cc
                  end do
               end do
               do u = 0, NB - 1
                  ff(NB, u) = -(jf(NB - 1, u) - jf(NB, u)) / 24.0d0
               end do
            else
               do n_i = 0, NB
                  do u = 0, NB - 1
                     plain_ln(n_i, u) = (.not. ((n_i == 0 .and. below) .or. (n_i == NB .and. above))) &
                          .and. (.not. cov_ln(n_i + 1, u)) .and. (.not. cov_ln(n_i + 2, u))
                     if (plain_ln(n_i, u) .and. n_i < NB) then
                        ff(n_i, u) = jf(n_i, u)
                     else
                        ff(n_i, u) = 0.0d0
                     end if
                  end do
               end do
               do n_i = 0, NB - 1
                  do u = 0, NB - 1
                     if (.not. plain_ln(n_i, u) .or. .not. plain_ln(n_i + 1, u)) cycle
                     cc = (jf(n_i, u) - jf(n_i + 1, u)) / 24.0d0
                     ff(n_i, u) = ff(n_i, u) + cc
                     ff(n_i + 1, u) = ff(n_i + 1, u) - cc
                  end do
               end do
               do s_i = 0, 1
                  if (s_i == 0 .and. .not. below) cycle
                  if (s_i == 1 .and. .not. above) cycle
                  do u = 0, NB - 1
                     rv = 0.0d0; tv = 0.0d0
                     do i = 0, 3
                        mc = merge(NP - 1 - i, i, s_i == 1)
                        rv = rv + FLUID_VAL4(i) * r_ln(mc, u)
                        tv = tv + FLUID_SLOPE4(i) * s_ln(mc, u)
                     end do
                     r1 = r_ln(merge(NP - 2, 1, s_i == 1), u)
                     r2 = r_ln(merge(NP - 3, 2, s_i == 1), u)
                     rv = max(min(r1, r2), min(max(r1, r2), rv))
                     ff(merge(NB, 0, s_i == 1), u) = (merge(-tv, tv, s_i == 1) / h_lv + flow(a)) * rv
                  end do
               end do
               do n_i = 0, NB
                  do u = 0, NB - 1
                     if (ff(n_i, u) /= 0.0d0) then
                        area = fluid_place_area(L, b, a, n_i, u, v, below, above)
                        ff(n_i, u) = ff(n_i, u) * area
                     end if
                  end do
               end do
            end if
            ci(modulo(a + 2, 3)) = v
            do n_i = 0, NB
               ci(a) = n_i
               cm = ci; cm(a) = n_i - 1
               do u = 0, NB - 1
                  ci(modulo(a + 1, 3)) = u
                  cm(modulo(a + 1, 3)) = u
                  y_blk(ci(0), ci(1), ci(2)) = y_blk(ci(0), ci(1), ci(2)) + ff(n_i, u)
                  y_blk(cm(0), cm(1), cm(2)) = y_blk(cm(0), cm(1), cm(2)) - ff(n_i, u)
               end do
            end do
            ci(modulo(a + 2, 3)) = v
            do i = 0, NB - 1
               m_i = i + 2
               ci(a) = i
               do u = 0, NB - 1
                  ci(modulo(a + 1, 3)) = u
                  lo_g = max(fluid_weno(g_ln(m_i - 1, u), g_ln(m_i, u), g_ln(m_i + 1, u)), 0.0d0)
                  hi_g = min(fluid_weno(g_ln(m_i + 2, u), g_ln(m_i + 1, u), g_ln(m_i, u)), 0.0d0)
                  sq(ci(0), ci(1), ci(2)) = sq(ci(0), ci(1), ci(2)) + max(lo_g*lo_g, hi_g*hi_g)
                  w_b = (16.0d0*(q_ln(m_i - 1, u) + q_ln(m_i + 1, u)) - q_ln(m_i - 2, u) - &
                       q_ln(m_i + 2, u) - 30.0d0*q_ln(m_i, u)) / 12.0d0
                  bend(ci(0), ci(1), ci(2)) = bend(ci(0), ci(1), ci(2)) + w_b
               end do
            end do
         end do
      end do
      do mc = 0, NB - 1
         do v = 0, NB - 1
            do u = 0, NB - 1
               ds_blk(u, v, mc) = -0.5d0 * sq(u, v, mc) + &
                    qp_fac * max(-1.0d0, min(1.0d0, bend(u, v, mc) / sqrt(max(L%psi_re(u, v, mc, b), FLUID_TINY))))
            end do
         end do
      end do
    end associate
  end subroutine fluid_block_rates

  subroutine fluid_rates(M, hbar, flow, has_z, z_re_a, z_im_a, z_re_b, z_im_b, t_frac, y_p, ds_c)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar, flow(0:2), t_frac
    logical, intent(in) :: has_z
    real(dp), intent(in), optional :: z_re_a(LO:HI,LO:HI,LO:HI,*), z_im_a(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(in), optional :: z_re_b(LO:HI,LO:HI,LO:HI,*), z_im_b(LO:HI,LO:HI,LO:HI,*)
    type(level_pad_t), intent(inout) :: y_p(MAX_LEV)
    type(level_cell_t), intent(inout) :: ds_c(MAX_LEV)
    integer :: top_f, lv, b

    top_f = min(M%top, M%first_wave - 1)
    do lv = M%base, top_f
       associate(L => M%lev(lv))
         !$omp parallel do schedule(dynamic,4) if(L%nb >= 16)
         do b = 1, L%nb
            call fluid_block_rates(M, lv, b, hbar, flow, has_z, z_re_a, z_im_a, z_re_b, z_im_b, t_frac, &
                 y_p(lv)%a(:,:,:,b), ds_c(lv)%a(:,:,:,b))
         end do
         !$omp end parallel do
       end associate
    end do
    do lv = top_f, M%base, -1
       if (lv > M%base) call cm_border_sum(M, lv, y_p(lv)%a, y_p(lv - 1)%a, 0.25d0)
       call cm_fold(M, lv, y_p(lv)%a, CM_F1)
    end do
  end subroutine fluid_rates

  function fluid_substeps(M, hbar, dtau) result(n_sub)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    real(dp), intent(in) :: hbar, dtau
    integer :: n_sub, top_f, lv, b, i, j, k, a, up, q(3), info
    real(dp) :: flow(0:2), rate, top_r, h_lv, sum_g, g_a, grad_v, rate_g

    call fluid_flow(M, hbar, flow)
    top_f = min(M%top, M%first_wave - 1)
    rate = 0.0d0
    do lv = M%base, top_f
       associate(L => M%lev(lv))
         h_lv = L%h
         top_r = 0.0d0
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                     sum_g = 0.0d0
                     do a = 0, 2
                        g_a = 0.0d0
                        do up = 0, 1
                           q = [i, j, k]
                           q(a + 1) = q(a + 1) + merge(1, -1, up == 1)
                           if (q(a + 1) < 0 .or. q(a + 1) >= NB) cycle
                           if (.not. is_leaf_cell(L%cv(b), q(1), q(2), q(3))) cycle
                           grad_v = (L%psi_im(q(1),q(2),q(3),b) - L%psi_im(i,j,k,b)) / h_lv * &
                                merge(1.0d0, -1.0d0, up == 1) + flow(a)
                           g_a = max(g_a, abs(grad_v))
                        end do
                        sum_g = sum_g + g_a
                     end do
                     top_r = max(top_r, sum_g)
                  end do
               end do
            end do
         end do
         rate = max(rate, max(top_r / (0.4d0 * h_lv), hbar / (0.3d0 * h_lv * h_lv)))
       end associate
    end do
    rate_g = rate
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(rate, rate_g, 1, MPI_DOUBLE_PRECISION, MPI_MAX, M%comm, info)
#endif
    n_sub = max(1, ceiling(max(1.0d0, abs(dtau) * rate_g)))
  end function fluid_substeps

  subroutine fluid_step(M, hbar, dtau, has_z, z_re_a, z_im_a, z_re_b, z_im_b, have_gain, gain_low)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar, dtau
    logical, intent(in) :: has_z, have_gain
    real(dp), intent(in), optional :: z_re_a(LO:HI,LO:HI,LO:HI,*), z_im_a(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(in), optional :: z_re_b(LO:HI,LO:HI,LO:HI,*), z_im_b(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(in), optional :: gain_low(LO:HI,LO:HI,LO:HI,*)
    real(dp), parameter :: AT_RK(4) = [0.0d0, 0.5d0, 0.5d0, 1.0d0]
    real(dp), parameter :: WT_RK(4) = [1.0d0/6.0d0, 1.0d0/3.0d0, 1.0d0/3.0d0, 1.0d0/6.0d0]
    type(level_pad_t) :: y_p(MAX_LEV)
    type(level_cell_t) :: ds_c(MAX_LEV), old_r(MAX_LEV), old_s(MAX_LEV), sum_r(MAX_LEV), sum_s(MAX_LEV)
    real(dp), allocatable :: known(:,:,:,:), under0(:,:,:,:), under1(:,:,:,:)
    real(dp) :: flow(0:2), floor_v, h3, nxt, added_loc, added_glob, dr, wv, ra, ia, rb, ib
    integer :: low_f, top_f, lv, b, i, j, k, st, info

    call fluid_flow(M, hbar, flow)
    low_f = M%first_wave - 1
    top_f = min(M%top, low_f)
    if (M%mean_mass > 0.0d0) then
       floor_v = FLUID_FLOOR_REL * M%mean_mass
    else
       floor_v = FLUID_FLOOR_REL
    end if
    if (has_z) then
       associate(LL => M%lev(low_f))
         allocate(known(LO:HI, LO:HI, LO:HI, max(LL%nb, 1)))
         call fluid_extend(M, hbar, z_re_a, z_im_a, known)
         deallocate(known)
         allocate(under0(0:NB-1, 0:NB-1, 0:NB-1, max(LL%nb, 1)))
         allocate(under1(0:NB-1, 0:NB-1, 0:NB-1, max(LL%nb, 1)))
         under0 = 0.0d0; under1 = 0.0d0
         do b = 1, LL%nb
            if (LL%cv(b) == 0_int64) cycle
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     ra = z_re_a(i,j,k,b); ia = z_im_a(i,j,k,b)
                     rb = z_re_b(i,j,k,b); ib = z_im_b(i,j,k,b)
                     under0(i,j,k,b) = LL%psi_im(i,j,k,b)
                     under1(i,j,k,b) = hbar * atan2(ib*ra - rb*ia, rb*ra + ib*ia)
                  end do
               end do
            end do
         end do
       end associate
    end if

    call alloc_level_pad_range(M, M%base, top_f, y_p)
    call alloc_level_cell_range(M, M%base, top_f, ds_c)
    call alloc_level_cell_range(M, M%base, top_f, old_r)
    call alloc_level_cell_range(M, M%base, top_f, old_s)
    call alloc_level_cell_range(M, M%base, top_f, sum_r)
    call alloc_level_cell_range(M, M%base, top_f, sum_s)
    do lv = M%base, top_f
       do b = 1, M%lev(lv)%nb
          old_r(lv)%a(:,:,:,b) = M%lev(lv)%psi_re(0:NB-1, 0:NB-1, 0:NB-1, b)
          old_s(lv)%a(:,:,:,b) = M%lev(lv)%psi_im(0:NB-1, 0:NB-1, 0:NB-1, b)
       end do
    end do

    added_loc = 0.0d0
    do st = 1, 4
       if (has_z) then
          call fluid_fill_state(M, .true., z_re_a, z_im_a, z_re_b, z_im_b, AT_RK(st), .true., under0, under1)
       else
          call fluid_fill_state(M, .false., t_frac=AT_RK(st), have_under=.false.)
       end if
       call fluid_rates(M, hbar, flow, has_z, z_re_a, z_im_a, z_re_b, z_im_b, AT_RK(st), y_p, ds_c)
       do lv = M%base, top_f
          associate(L => M%lev(lv))
            h3 = L%h**3
            if (st < 4) then
               nxt = AT_RK(st + 1) * dtau
            else
               nxt = dtau
            end if
            do b = 1, L%nb
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                        dr = y_p(lv)%a(i,j,k,b) / L%h
                        if (lv == low_f .and. have_gain) then
                           dr = dr - gain_low(i,j,k,b) / (dtau * h3)
                        end if
                        wv = cell_weight(L, b, i, j, k)
                        dr = dr / wv
                        sum_r(lv)%a(i,j,k,b) = sum_r(lv)%a(i,j,k,b) + WT_RK(st) * dr
                        sum_s(lv)%a(i,j,k,b) = sum_s(lv)%a(i,j,k,b) + WT_RK(st) * ds_c(lv)%a(i,j,k,b)
                        if (st < 4) then
                           L%psi_re(i,j,k,b) = old_r(lv)%a(i,j,k,b) + nxt * dr
                           L%psi_im(i,j,k,b) = old_s(lv)%a(i,j,k,b) + nxt * ds_c(lv)%a(i,j,k,b)
                        else
                           L%psi_re(i,j,k,b) = old_r(lv)%a(i,j,k,b) + nxt * sum_r(lv)%a(i,j,k,b)
                           L%psi_im(i,j,k,b) = old_s(lv)%a(i,j,k,b) + nxt * sum_s(lv)%a(i,j,k,b)
                           if (L%psi_re(i,j,k,b) < floor_v) then
                              added_loc = added_loc + (floor_v - L%psi_re(i,j,k,b)) * h3 * wv
                              L%psi_re(i,j,k,b) = floor_v
                           end if
                        end if
                     end do
                  end do
               end do
            end do
          end associate
       end do
    end do
    added_glob = added_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(added_loc, added_glob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
#endif
    M%fluid_added = M%fluid_added + added_glob
    if (allocated(under0)) deallocate(under0, under1)
    call free_level_pad_range(M%base, top_f, y_p)
    call free_level_cell_range(M%base, top_f, ds_c)
    call free_level_cell_range(M%base, top_f, old_r)
    call free_level_cell_range(M%base, top_f, old_s)
    call free_level_cell_range(M%base, top_f, sum_r)
    call free_level_cell_range(M%base, top_f, sum_s)
  end subroutine fluid_step

  function fluid_dt_max(M, hbar, fourpi) result(dt_out)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    real(dp), intent(in) :: hbar, fourpi
    real(dp) :: dt_out, h_f, most_loc, most_glob
    integer :: top_f, lv, b, i, j, k, info

    top_f = min(M%top, M%first_wave - 1)
    h_f = M%lev(top_f)%h
    most_loc = 0.0d0
    do lv = M%base, top_f
       associate(L => M%lev(lv))
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (is_leaf_cell(L%cv(b), i, j, k)) then
                        most_loc = max(most_loc, L%psi_re(i,j,k,b))
                     end if
                  end do
               end do
            end do
         end do
       end associate
    end do
    most_glob = most_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(most_loc, most_glob, 1, MPI_DOUBLE_PRECISION, MPI_MAX, M%comm, info)
#endif
    dt_out = min(4.0d0 * h_f * h_f / (3.0d0 * PI_DP * hbar), &
         0.6d0 / sqrt(max(fourpi, FLUID_TINY) * max(most_glob, FLUID_TINY)))
  end function fluid_dt_max

  function fluid_too_fast(M, hbar, z_re, z_im) result(frac)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    real(dp), intent(in) :: hbar
    real(dp), intent(in) :: z_re(LO:HI,LO:HI,LO:HI,*), z_im(LO:HI,LO:HI,LO:HI,*)
    real(dp) :: frac, flow(0:2), ml(2), mg(2), turn_v, rho_v
    integer :: low_f, b, i, j, k, a, up, n_c(0:2), q(0:2), info
    logical :: beside

    frac = 0.0d0
    if (M%first_wave <= M%base .or. M%top < M%first_wave) return
    call fluid_flow(M, hbar, flow)
    low_f = M%first_wave - 1
    ml = 0.0d0
    associate(L => M%lev(low_f))
      do b = 1, L%nb
         if (L%cv(b) == 0_int64) cycle
         do k = 0, NB - 1
            do j = 0, NB - 1
               do i = 0, NB - 1
                  if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                  beside = .false.
                  turn_v = 0.0d0
                  do a = 0, 2
                     do up = 0, 1
                        n_c = [i, j, k]
                        n_c(a) = n_c(a) + merge(1, -1, up == 1)
                        if (.not. cm_covered(L%cv(b), n_c(0), n_c(1), n_c(2))) cycle
                        beside = .true.
                        if (up == 1) then
                           q = [i, j, k]
                        else
                           q = n_c
                        end if
                        n_c = q; n_c(a) = q(a) + 1
                        turn_v = max(turn_v, abs(fluid_link(hbar, flow, &
                             z_re(q(0),q(1),q(2),b), z_im(q(0),q(1),q(2),b), &
                             z_re(n_c(0),n_c(1),n_c(2),b), z_im(n_c(0),n_c(1),n_c(2),b), a, L%h) + flow(a)*L%h) / hbar)
                     end do
                  end do
                  if (beside) then
                     rho_v = max(L%psi_re(i,j,k,b), 0.0d0)
                     ml(1) = ml(1) + rho_v
                     if (turn_v > TWOPI_DP / 3.0d0) ml(2) = ml(2) + rho_v
                  end if
               end do
            end do
         end do
      end do
    end associate
    mg = ml
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(ml, mg, 2, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
#endif
    if (mg(1) > 0.0d0) frac = mg(2) / mg(1)
  end function fluid_too_fast

  subroutine fluid_energy(M, hbar, kin_qp, mom)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar
    real(dp), intent(out) :: kin_qp, mom(3)
    real(dp), allocatable :: z_re(:,:,:,:), z_im(:,:,:,:)
    real(dp) :: flow(0:2), s_loc(4), s_glob(4), h3, half_qp, g_v, e_v, w_v
    real(dp) :: r_ln(0:NP-1, 0:NB-1), s_ln(0:NP-1, 0:NB-1)
    logical :: cov_ln(0:NP-1, 0:NB-1), has_w
    integer :: low_f, top_f, lv, b, a, v, i, u, m_i, ci(0:2), info

    kin_qp = 0.0d0; mom = 0.0d0
    if (M%first_wave <= M%base) return
    call fluid_flow(M, hbar, flow)
    low_f = max(M%base, M%first_wave - 1)
    top_f = min(M%top, low_f)
    has_w = (M%top >= M%first_wave)
    if (has_w) then
       allocate(z_re(LO:HI, LO:HI, LO:HI, max(M%lev(low_f)%nb, 1)))
       allocate(z_im(LO:HI, LO:HI, LO:HI, max(M%lev(low_f)%nb, 1)))
       call fluid_wave(M, hbar, z_re, z_im)
       call fluid_covered(M, z_re, z_im)
       call fluid_fill_state(M, .true., z_re, z_im, z_re, z_im, 0.0d0, .false.)
    else
       call fluid_fill_state(M, .false., t_frac=0.0d0, have_under=.false.)
    end if
    s_loc = 0.0d0
    do lv = M%base, top_f
       associate(L => M%lev(lv))
         h3 = L%h**3
         half_qp = 0.5d0 * hbar * hbar / (144.0d0 * L%h * L%h)
         do b = 1, L%nb
            do a = 0, 2
               do v = 0, NB - 1
                  if (has_w) then
                     call fluid_take_lines(M, lv, b, a, v, hbar, flow, .true., z_re, z_im, z_re, z_im, 0.0d0, r_ln, s_ln, cov_ln)
                  else
                     call fluid_take_lines(M, lv, b, a, v, hbar, flow, .false., t_frac=0.0d0, r_ln=r_ln, s_ln=s_ln, cov_ln=cov_ln)
                  end if
                  ci(modulo(a + 2, 3)) = v
                  do i = 0, NB - 1
                     m_i = i + 2
                     ci(a) = i
                     do u = 0, NB - 1
                        if (cov_ln(m_i, u)) cycle
                        ci(modulo(a + 1, 3)) = u
                        g_v = (8.0d0*(s_ln(m_i + 1, u) - s_ln(m_i - 1, u)) - (s_ln(m_i + 2, u) - s_ln(m_i - 2, u))) / (12.0d0 * L%h) + flow(a)
                        e_v = 8.0d0*(sqrt(r_ln(m_i + 1, u)) - sqrt(r_ln(m_i - 1, u))) - (sqrt(r_ln(m_i + 2, u)) - sqrt(r_ln(m_i - 2, u)))
                        w_v = h3 * cell_weight(L, b, ci(0), ci(1), ci(2))
                        s_loc(1) = s_loc(1) + w_v * (0.5d0 * r_ln(m_i, u) * g_v * g_v + half_qp * e_v * e_v)
                        s_loc(2 + a) = s_loc(2 + a) + w_v * r_ln(m_i, u) * g_v
                     end do
                  end do
               end do
            end do
         end do
       end associate
    end do
    s_glob = s_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(s_loc, s_glob, 4, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
#endif
    kin_qp = s_glob(1)
    mom(1:3) = s_glob(2:4)
    if (allocated(z_re)) deallocate(z_re, z_im)
  end subroutine fluid_energy

  subroutine scale_all_field(M, fac)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: fac
    integer :: lv, b
    do lv = M%base, M%top
       associate(L => M%lev(lv))
         if (lv < M%first_wave) then
            do b = 1, L%nb
               L%psi_re(0:NB-1,0:NB-1,0:NB-1,b) = (fac * fac) * L%psi_re(0:NB-1,0:NB-1,0:NB-1,b)
            end do
         else
            do b = 1, L%nb
               L%psi_re(0:NB-1,0:NB-1,0:NB-1,b) = fac * L%psi_re(0:NB-1,0:NB-1,0:NB-1,b)
               L%psi_im(0:NB-1,0:NB-1,0:NB-1,b) = fac * L%psi_im(0:NB-1,0:NB-1,0:NB-1,b)
            end do
         end if
       end associate
    end do
  end subroutine scale_all_field

  subroutine fluid_mark_octants(M, hbar, dtau, rho_gate, bend_lim, steps_lim, max_lv, &
       has_z, z_re, z_im, known, want_arr)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar, dtau, rho_gate, bend_lim, steps_lim
    integer, intent(in) :: max_lv
    logical, intent(in) :: has_z
    real(dp), intent(in), optional :: z_re(LO:HI,LO:HI,LO:HI,*), z_im(LO:HI,LO:HI,LO:HI,*)
    real(dp), intent(in), optional :: known(LO:HI,LO:HI,LO:HI,*)
    type(level_cell_t), intent(inout) :: want_arr(MAX_LEV)   ! stores 0/1 per octant at (0..1,0..1,0..1,b)
    real(dp) :: flow(0:2), ahead, bend(0:NB-1,0:NB-1,0:NB-1), meet(0:NB-1,0:NB-1,0:NB-1)
    real(dp) :: r_ln(0:NP-1,0:NB-1), s_ln(0:NP-1,0:NB-1), dense, much, soon, c2, lo_l, hi_l
    logical :: cov_ln(0:NP-1,0:NB-1), bad
    integer :: top_f, low_f, lv, b, a, v, i, u, m_i, ci(0:2), d_c(0:2), p_m(0:2), p_p(0:2), o_b(0:2)
    logical :: w_oct(0:1,0:1,0:1), st_oct(0:1,0:1,0:1), is_fine

    call fluid_flow(M, hbar, flow)
    low_f = M%first_wave - 1
    top_f = min(M%top, low_f)
    ahead = steps_lim * abs(dtau)
    if (has_z) then
       call fluid_fill_state(M, .true., z_re, z_im, z_re, z_im, 0.0d0, .false.)
    else
       call fluid_fill_state(M, .false., t_frac=0.0d0, have_under=.false.)
    end if
    do lv = M%base, top_f
       associate(L => M%lev(lv))
         want_arr(lv)%a = 0.0d0
         do b = 1, L%nb
            bend = 0.0d0
            meet = 0.0d0
            do a = 0, 2
               do v = 0, NB - 1
                  if (has_z) then
                     call fluid_take_lines(M, lv, b, a, v, hbar, flow, .true., z_re, z_im, z_re, z_im, 0.0d0, r_ln, s_ln, cov_ln)
                  else
                     call fluid_take_lines(M, lv, b, a, v, hbar, flow, .false., t_frac=0.0d0, r_ln=r_ln, s_ln=s_ln, cov_ln=cov_ln)
                  end if
                  ci(modulo(a + 2, 3)) = v
                  do i = 0, NB - 1
                     m_i = i + 2
                     ci(a) = i
                     do u = 0, NB - 1
                        ci(modulo(a + 1, 3)) = u
                        bend(ci(0),ci(1),ci(2)) = bend(ci(0),ci(1),ci(2)) + &
                             (sqrt(r_ln(m_i - 1, u)) + sqrt(r_ln(m_i + 1, u))) / sqrt(r_ln(m_i, u)) - 2.0d0
                        meet(ci(0),ci(1),ci(2)) = max(meet(ci(0),ci(1),ci(2)), &
                             (2.0d0*s_ln(m_i, u) - s_ln(m_i - 1, u) - s_ln(m_i + 1, u)) / (L%h * L%h))
                     end do
                  end do
               end do
            end do
            w_oct = .false.; st_oct = .false.
            do v = 0, NB - 1
               do u = 0, NB - 1
                  do i = 0, NB - 1
                     o_b = [ishft(i,-2), ishft(u,-2), ishft(v,-2)]
                     dense = L%psi_re(i,u,v,b) / max(rho_gate, FLUID_TINY)
                     much = abs(bend(i,u,v)) / bend_lim
                     soon = meet(i,u,v) * ahead
                     if (dense > 1.0d0 .and. (much > 1.0d0 .or. soon > 1.0d0)) w_oct(o_b(0),o_b(1),o_b(2)) = .true.
                     if (dense > 0.5d0 .and. (much > 0.5d0 .or. soon > 0.5d0)) st_oct(o_b(0),o_b(1),o_b(2)) = .true.
                  end do
               end do
            end do
            if (lv == low_f .and. M%top >= M%first_wave .and. has_z .and. L%cv(b) /= 0_int64) then
               do v = 0, NB - 1
                  do u = 0, NB - 1
                     do i = 0, NB - 1
                        if (is_leaf_cell(L%cv(b), i, u, v)) cycle
                        o_b = [ishft(i,-2), ishft(u,-2), ishft(v,-2)]
                        if (st_oct(o_b(0),o_b(1),o_b(2))) cycle
                        c2 = -6.0d0 * hypot(z_re(i,u,v,b), z_im(i,u,v,b))
                        bad = (known(i,u,v,b) == 0.0d0)
                        do a = 0, 2
                           d_c = [i, u, v]
                           p_m = d_c; p_m(a) = d_c(a) - 1
                           p_p = d_c; p_p(a) = d_c(a) + 1
                           lo_l = fluid_link(hbar, flow, z_re(p_m(0),p_m(1),p_m(2),b), z_im(p_m(0),p_m(1),p_m(2),b), &
                                z_re(i,u,v,b), z_im(i,u,v,b), a, L%h)
                           hi_l = fluid_link(hbar, flow, z_re(i,u,v,b), z_im(i,u,v,b), &
                                z_re(p_p(0),p_p(1),p_p(2),b), z_im(p_p(0),p_p(1),p_p(2),b), a, L%h)
                           c2 = c2 + hypot(z_re(p_m(0),p_m(1),p_m(2),b), z_im(p_m(0),p_m(1),p_m(2),b)) + &
                                hypot(z_re(p_p(0),p_p(1),p_p(2),b), z_im(p_p(0),p_p(1),p_p(2),b))
                           if (max(abs(lo_l), abs(hi_l)) > 0.5d0 * PI_DP * hbar .or. &
                                (lo_l - hi_l) / (L%h * L%h) * ahead > 0.5d0) bad = .true.
                           if ((known(p_m(0),p_m(1),p_m(2),b) /= 0.0d0 .and. &
                                abs(L%psi_im(i,u,v,b) - L%psi_im(p_m(0),p_m(1),p_m(2),b) - lo_l) > PI_DP * hbar) .or. &
                                (known(p_p(0),p_p(1),p_p(2),b) /= 0.0d0 .and. &
                                abs(L%psi_im(p_p(0),p_p(1),p_p(2),b) - L%psi_im(i,u,v,b) - hi_l) > PI_DP * hbar)) bad = .true.
                        end do
                        if (bad .or. abs(c2) > 0.5d0 * bend_lim * hypot(z_re(i,u,v,b), z_im(i,u,v,b))) then
                           st_oct(o_b(0),o_b(1),o_b(2)) = .true.
                        end if
                     end do
                  end do
               end do
            end if
            do v = 0, 1
               do u = 0, 1
                  do i = 0, 1
                     is_fine = btest(L%cv(b), cm_oct_bit(i, u, v))
                     if (lv < max_lv) then
                        if ((is_fine .and. st_oct(i,u,v)) .or. ((.not. is_fine) .and. w_oct(i,u,v))) then
                           want_arr(lv)%a(i,u,v,b) = 1.0d0
                        end if
                     end if
                  end do
               end do
            end do
         end do
       end associate
    end do
  end subroutine fluid_mark_octants

  subroutine from_amplitude_level(M, lv, action_s, phase_c)
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: action_s, phase_c
    integer :: b, i, j, k, xyz(3)
    real(dp) :: xw(3), amp, ph, turn_v
    logical :: is_fl
    is_fl = (lv < M%first_wave)
    associate(L => M%lev(lv))
      do b = 1, L%nb
         call cm_key_xyz(L%key(b), xyz)
         do k = 0, NB - 1
            xw(3) = (dble(NB*xyz(3) + k) + 0.5d0) * L%h / M%boxlen_eff
            do j = 0, NB - 1
               xw(2) = (dble(NB*xyz(2) + j) + 0.5d0) * L%h / M%boxlen_eff
               do i = 0, NB - 1
                  xw(1) = (dble(NB*xyz(1) + i) + 0.5d0) * L%h / M%boxlen_eff
                  amp = L%psi_re(i,j,k,b)
                  if (is_fl) then
                     L%psi_re(i,j,k,b) = amp * amp
                     L%psi_im(i,j,k,b) = L%psi_im(i,j,k,b) * action_s
                  else
                     turn_v = dble(M%turns(1))*xw(1) + dble(M%turns(2))*xw(2) + dble(M%turns(3))*xw(3)
                     ph = L%psi_im(i,j,k,b) * phase_c + TWOPI_DP * turn_v
                     L%psi_re(i,j,k,b) = amp * cos(ph)
                     L%psi_im(i,j,k,b) = amp * sin(ph)
                  end if
               end do
            end do
         end do
      end do
    end associate
  end subroutine from_amplitude_level

  ! ================================================================
  ! Bessel / Tal-Ezer & Kosloff Chebyshev propagator
  ! ================================================================
  subroutine compute_bessel_j(x, J_out, m_out)
    real(dp), intent(in) :: x
    real(dp), allocatable, intent(out) :: J_out(:)
    integer, intent(out) :: m_out
    real(dp) :: r, far, t, ssum
    real(dp), allocatable :: J(:)
    integer :: m, n

    r = abs(x)
    far = r + 16.0d0 * (r ** (1.0d0/3.0d0)) + 30.0d0
    m = 1
    t = 1.0d0
    do while (t > 1.0d-20 .and. dble(m) < far)
       t = t * 0.5d0 * r / dble(m)
       m = m + 1
    end do
    allocate(J(0:m))
    J = 0.0d0
    J(m) = 0.0d0
    J(m - 1) = 1.0d-300
    do n = m - 1, 1, -1
       J(n - 1) = 2.0d0 * dble(n) / r * J(n) - J(n + 1)
    end do
    ssum = 0.0d0
    do n = 0, m - 1, 2
       if (n == 0) then
          ssum = ssum + J(n)
       else
          ssum = ssum + 2.0d0 * J(n)
       end if
    end do
    do n = 0, m - 1
       if (x < 0.0d0 .and. iand(n, 1) == 1) then
          J(n) = J(n) / (-ssum)
       else
          J(n) = J(n) / ssum
       end if
    end do
    do while (m > 1)
       if (abs(J(m - 1)) >= 1.0d-17) exit
       m = m - 1
    end do
    m_out = m
    allocate(J_out(0:m-1))
    J_out(0:m-1) = J(0:m-1)
    deallocate(J)
  end subroutine compute_bessel_j

  subroutine drift_cheb_level_step(nb_loc, n, part, inv_top2, cr, ci, &
       psi_re, psi_im, y_lv, now_lv, old_lv, out_re_lv, out_im_lv)
    integer, intent(in) :: nb_loc, n, part
    real(dp), intent(in) :: inv_top2, cr, ci
    real(dp), intent(in) :: psi_re(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(in) :: psi_im(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(in) :: y_lv(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(inout) :: now_lv(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(inout) :: old_lv(0:NB-1, 0:NB-1, 0:NB-1, nb_loc)
    real(dp), intent(inout) :: out_re_lv(0:NB-1, 0:NB-1, 0:NB-1, nb_loc)
    real(dp), intent(inout) :: out_im_lv(0:NB-1, 0:NB-1, 0:NB-1, nb_loc)
    integer :: b, i, j, k
    real(dp) :: xt, v
    if (nb_loc <= 0) return
    !$omp parallel do private(k,j,i,xt,v) schedule(static) if(nb_loc >= 16)
    do b = 1, nb_loc
       do k = 0, NB - 1
          do j = 0, NB - 1
             do i = 0, NB - 1
                if (n == 0) then
                   if (part == 0) then
                      v = psi_re(i, j, k, b)
                   else
                      v = psi_im(i, j, k, b)
                   end if
                else
                   xt = inv_top2 * y_lv(i, j, k, b) - now_lv(i, j, k, b)
                   if (n == 1) then
                      v = xt
                   else
                      v = 2.0d0 * xt - old_lv(i, j, k, b)
                   end if
                end if
                old_lv(i, j, k, b) = now_lv(i, j, k, b)
                now_lv(i, j, k, b) = v
                out_re_lv(i, j, k, b) = out_re_lv(i, j, k, b) + cr * v
                out_im_lv(i, j, k, b) = out_im_lv(i, j, k, b) + ci * v
             end do
          end do
       end do
    end do
    !$omp end parallel do
  end subroutine drift_cheb_level_step

  subroutine drift_copy_level_out(nb_loc, out_re_lv, out_im_lv, psi_re, psi_im)
    integer, intent(in) :: nb_loc
    real(dp), intent(in) :: out_re_lv(0:NB-1, 0:NB-1, 0:NB-1, nb_loc)
    real(dp), intent(in) :: out_im_lv(0:NB-1, 0:NB-1, 0:NB-1, nb_loc)
    real(dp), intent(inout) :: psi_re(LO:HI, LO:HI, LO:HI, nb_loc)
    real(dp), intent(inout) :: psi_im(LO:HI, LO:HI, LO:HI, nb_loc)
    integer :: b
    if (nb_loc <= 0) return
    !$omp parallel do schedule(static) if(nb_loc >= 16)
    do b = 1, nb_loc
       psi_re(0:NB-1, 0:NB-1, 0:NB-1, b) = out_re_lv(:,:,:,b)
       psi_im(0:NB-1, 0:NB-1, 0:NB-1, b) = out_im_lv(:,:,:,b)
    end do
    !$omp end parallel do
  end subroutine drift_copy_level_out

  subroutine mesh_drift(M, hbar, dtau, terms_used)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar, dtau
    integer, intent(out) :: terms_used
    real(dp) :: h_top, top_eig, R, inv_top2, sz, turn, cr, ci
    real(dp), allocatable :: BJ(:)
    type(level_pad_t) :: now_a(MAX_LEV), y_a(MAX_LEV)
    type(level_cell_t) :: old_a(MAX_LEV), out_re(MAX_LEV), out_im(MAX_LEV)
    integer :: terms, part, n, lv

    terms_used = 0
    if (hbar <= 0.0d0 .or. dtau == 0.0d0) return
    h_top = M%lev(M%top)%h
    top_eig = TOP_BOUND / (h_top * h_top)
    R = 0.25d0 * hbar * dtau * top_eig
    if (R == 0.0d0) return
    inv_top2 = 2.0d0 / top_eig
    call compute_bessel_j(R, BJ, terms)
    terms_used = terms

    call alloc_level_pad(M, now_a)
    call alloc_level_pad(M, y_a)
    call alloc_level_cell(M, old_a)
    call alloc_level_cell(M, out_re)
    call alloc_level_cell(M, out_im)

    do part = 0, 1
       do n = 0, terms - 1
          if (n == 0) then
             sz = BJ(n)
          else
             sz = 2.0d0 * BJ(n)
          end if
          turn = -R - 0.5d0 * PI_DP * dble(modulo(n + 3*part, 4))
          cr = sz * cos(turn)
          ci = sz * sin(turn)
          if (n > 0) call apply_l(M, now_a, y_a)
          do lv = M%base, M%top
             if (M%lev(lv)%nb > 0) then
                call drift_cheb_level_step(M%lev(lv)%nb, n, part, inv_top2, cr, ci, &
                     M%lev(lv)%psi_re, M%lev(lv)%psi_im, y_a(lv)%a, now_a(lv)%a, &
                     old_a(lv)%a, out_re(lv)%a, out_im(lv)%a)
             end if
          end do
       end do
    end do

    do lv = M%base, M%top
       if (M%lev(lv)%nb > 0) then
          call drift_copy_level_out(M%lev(lv)%nb, out_re(lv)%a, out_im(lv)%a, &
               M%lev(lv)%psi_re, M%lev(lv)%psi_im)
       end if
    end do

    deallocate(BJ)
    call free_level_pad(M, now_a)
    call free_level_pad(M, y_a)
    call free_level_cell(M, old_a)
    call free_level_cell(M, out_re)
    call free_level_cell(M, out_im)
  end subroutine mesh_drift

  ! ================================================================
  ! Diagnostics: mass, kinetic energy, fast share, Hermitian audit
  ! ================================================================
  subroutine mesh_totals(M, hbar, nrefine_dB, mass_out, kin_out, pot_out, rho_max_out, fast_out)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar
    integer, intent(in) :: nrefine_dB
    real(dp), intent(out) :: mass_out, kin_out, pot_out, rho_max_out, fast_out
    type(level_pad_t) :: xre(MAX_LEV), xim(MAX_LEV)
    type(level_cell_t) :: rho_c(MAX_LEV), k2_c(MAX_LEV)
    integer :: lv, low_op, b, i, j, k, a, n, u, v, mc, c_lo, c_hi, idx, kind_id, o, q, ci, cj, ck, info
    integer :: d(0:2), d1(0:2), d2(0:2)
    real(dp) :: vol, rval, wv, mloc, ploc, kloc, rmax_loc, lost_loc, s_g, gsum, msum, omass
    real(dp) :: df, dg, wf, lim_k2, vals(4), gvals(4), fl_kin, fl_mom(3)
    real(dp), allocatable :: z_re(:,:,:,:), z_im(:,:,:,:)
    logical :: is_fine, beyond, has_fl, has_w

    has_fl = (M%first_wave > M%base)
    has_w = (M%top >= M%first_wave)
    low_op = merge(max(M%base, M%first_wave - 1), M%base, has_fl)
    call alloc_level_pad(M, xre)
    call alloc_level_pad(M, xim)
    call alloc_level_cell(M, rho_c)
    call alloc_level_cell(M, k2_c)
    if (has_fl .and. has_w) then
       allocate(z_re(LO:HI, LO:HI, LO:HI, max(M%lev(low_op)%nb, 1)))
       allocate(z_im(LO:HI, LO:HI, LO:HI, max(M%lev(low_op)%nb, 1)))
       call fluid_wave(M, hbar, z_re, z_im)
       call fluid_covered(M, z_re, z_im)
       xre(low_op)%a = z_re
       xim(low_op)%a = z_im
       deallocate(z_re, z_im)
    end if
    do lv = M%first_wave, M%top
       do b = 1, M%lev(lv)%nb
          xre(lv)%a(0:NB-1,0:NB-1,0:NB-1,b) = M%lev(lv)%psi_re(0:NB-1,0:NB-1,0:NB-1,b)
          xim(lv)%a(0:NB-1,0:NB-1,0:NB-1,b) = M%lev(lv)%psi_im(0:NB-1,0:NB-1,0:NB-1,b)
       end do
    end do
    if (has_w) then
       call fill_around_range(M, low_op, xre)
       call fill_around_range(M, low_op, xim)
    end if

    mloc = 0.0d0; ploc = 0.0d0; kloc = 0.0d0; rmax_loc = 0.0d0
    do lv = M%base, M%top
       associate(L => M%lev(lv))
         vol = L%h**3
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                     if (lv < M%first_wave) then
                        rval = max(L%psi_re(i,j,k,b), 0.0d0)
                     else
                        rval = xre(lv)%a(i,j,k,b)**2 + xim(lv)%a(i,j,k,b)**2
                     end if
                     rho_c(lv)%a(i,j,k,b) = rval
                     wv = cell_weight(L, b, i, j, k)
                     mloc = mloc + vol * rval * wv
                     ploc = ploc + vol * rval * wv * L%phi(i,j,k,b)
                     if (rval > rmax_loc) rmax_loc = rval
                     if (lv < M%first_wave) cycle
                     s_g = 0.0d0
                     ! x
                     beyond = (i == 0 .and. open_side_d(L, b, 13, 0, 0))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i-1,j,k,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i-1,j,k,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     beyond = (i == NB-1 .and. open_side_d(L, b, 13, 0, 1))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i+1,j,k,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i+1,j,k,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     ! y
                     beyond = (j == 0 .and. open_side_d(L, b, 13, 1, 0))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i,j-1,k,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i,j-1,k,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     beyond = (j == NB-1 .and. open_side_d(L, b, 13, 1, 1))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i,j+1,k,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i,j+1,k,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     ! z
                     beyond = (k == 0 .and. open_side_d(L, b, 13, 2, 0))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i,j,k-1,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i,j,k-1,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     beyond = (k == NB-1 .and. open_side_d(L, b, 13, 2, 1))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i,j,k+1,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i,j,k+1,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     k2_c(lv)%a(i,j,k,b) = s_g / (L%h * L%h)
                  end do
               end do
            end do
            if (lv < M%first_wave) cycle
            ! Exact operator kinetic sum: h / 576 * w * |G psi|^2
            do a = 0, 2
               do v = 0, NB - 1
                  do u = 0, NB - 1
                     do n = 0, NB
                        if (L%at(b) == 0) then
                           if (n < NB) then; kind_id = R_PLAIN; else; kind_id = R_NONE; end if
                           wf = 1.0d0
                        else
                           kind_id = L%bb(L%at(b))%kind(n, 2*ishft(v,-2)+ishft(u,-2), a)
                           wf = L%bb(L%at(b))%w(n, u, v, a)
                        end if
                        if (kind_id == R_NONE) cycle
                        c_lo = 0; if (n == 0) c_lo = 1
                        c_hi = 5; if (n == NB) c_hi = 4
                        df = 0.0d0; dg = 0.0d0
                        do mc = c_lo, c_hi
                           idx = n + mc - 3
                           if (a == 0) then
                              df = df + ROW_C(mc, kind_id) * xre(lv)%a(idx, u, v, b)
                              dg = dg + ROW_C(mc, kind_id) * xim(lv)%a(idx, u, v, b)
                           else if (a == 1) then
                              df = df + ROW_C(mc, kind_id) * xre(lv)%a(v, idx, u, b)
                              dg = dg + ROW_C(mc, kind_id) * xim(lv)%a(v, idx, u, b)
                           else
                              df = df + ROW_C(mc, kind_id) * xre(lv)%a(u, v, idx, b)
                              dg = dg + ROW_C(mc, kind_id) * xim(lv)%a(u, v, idx, b)
                           end if
                        end do
                        kloc = kloc + (L%h / 576.0d0) * wf * (df*df + dg*dg)
                     end do
                  end do
               end do
            end do
         end do
       end associate
    end do

    do lv = M%top, M%first_wave + 1, -1
       call cm_restrict_mean_cell(M, lv, k2_c(lv)%a, k2_c(lv - 1)%a)
       call cm_restrict_mean_cell(M, lv, rho_c(lv)%a, rho_c(lv - 1)%a)
    end do
    lim_k2 = (TWOPI_DP / dble(max(nrefine_dB, 1)))**2
    lost_loc = 0.0d0
    do lv = M%first_wave, M%top
       associate(L => M%lev(lv))
         vol = L%h**3
         do b = 1, L%nb
            do o = 0, 7
               is_fine = btest(L%cv(b), cm_oct_bit(iand(o,1), iand(ishft(o,-1),1), ishft(o,-2)))
               if (is_fine) cycle
               gsum = 0.0d0; msum = 0.0d0; omass = 0.0d0
               do q = 0, 63
                  ci = 4*iand(o,1) + iand(q,3)
                  cj = 4*iand(ishft(o,-1),1) + iand(ishft(q,-2),3)
                  ck = 4*ishft(o,-2) + ishft(q,-4)
                  gsum = gsum + k2_c(lv)%a(ci,cj,ck,b)
                  msum = msum + rho_c(lv)%a(ci,cj,ck,b)
                  omass = omass + rho_c(lv)%a(ci,cj,ck,b) * cell_weight(L, b, ci, cj, ck)
               end do
               if (M%n_zoom > 0) then
                  block
                    integer :: b_xyz_t(3)
                    call cm_key_xyz(L%key(b), b_xyz_t)
                    if (zoom_rule_fn(M, lv, b_xyz_t, o) < 0) then
                       if (gsum * L%h * L%h > max(lim_k2, (TWOPI_DP / 8.0d0)**2) * msum) &
                            lost_loc = lost_loc + omass * vol
                       cycle
                    end if
                  end block
               end if
               if (gsum * L%h * L%h > lim_k2 * msum) lost_loc = lost_loc + omass * vol
            end do
         end do
       end associate
    end do

    vals = [mloc, kloc, ploc, lost_loc]
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(vals, gvals, 4, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
    call MPI_ALLREDUCE(rmax_loc, rho_max_out, 1, MPI_DOUBLE_PRECISION, MPI_MAX, M%comm, info)
#else
    gvals = vals
    rho_max_out = rmax_loc
#endif
    fl_kin = 0.0d0; fl_mom = 0.0d0
    if (has_fl) call fluid_energy(M, hbar, fl_kin, fl_mom)
    mass_out = gvals(1)
    kin_out = 0.5d0 * hbar * hbar * gvals(2) + fl_kin
    pot_out = 0.5d0 * gvals(3)
    if (mass_out > 0.0d0) then
       fast_out = gvals(4) / mass_out
    else
       fast_out = 0.0d0
    end if
    call free_level_pad(M, xre)
    call free_level_pad(M, xim)
    call free_level_cell(M, rho_c)
    call free_level_cell(M, k2_c)
  end subroutine mesh_totals

  function mesh_mass(M) result(mass_out)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    real(dp) :: mass_out, mloc, vol, rval
    integer :: lv, b, i, j, k, info
    mloc = 0.0d0
    do lv = M%base, M%top
       associate(L => M%lev(lv))
         vol = L%h**3
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                     if (lv < M%first_wave) then
                        rval = L%psi_re(i,j,k,b)
                     else
                        rval = L%psi_re(i,j,k,b)**2 + L%psi_im(i,j,k,b)**2
                     end if
                     mloc = mloc + vol * cell_weight(L, b, i, j, k) * rval
                  end do
               end do
            end do
         end do
       end associate
    end do
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(mloc, mass_out, 1, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
#else
    mass_out = mloc
#endif
  end function mesh_mass

  subroutine mesh_audit(M, null_defect, lin_defect, herm_err)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(out) :: null_defect, lin_defect, herm_err
    type(level_pad_t) :: p(MAX_LEV), q(MAX_LEV), lp(MAX_LEV), lq(MAX_LEV)
    integer :: lv, b, i, j, k, xyz(3), info
    real(dp) :: x(3), vol, wv, s_loc(4), s_glob(4), vol_loc, vol_glob, vol_exact

    call alloc_level_pad(M, p)
    call alloc_level_pad(M, q)
    call alloc_level_pad(M, lp)
    call alloc_level_pad(M, lq)

    vol_loc = 0.0d0
    do lv = M%base, M%top
       associate(L => M%lev(lv))
         vol = L%h**3
         do b = 1, L%nb
            call cm_key_xyz(L%key(b), xyz)
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     p(lv)%a(i,j,k,b) = 1.0d0
                     if (is_leaf_cell(L%cv(b), i, j, k)) vol_loc = vol_loc + vol * cell_weight(L, b, i, j, k)
                  end do
               end do
            end do
         end do
       end associate
    end do
    call apply_l(M, p, lp)
    s_loc = 0.0d0
    do lv = M%base, M%top
       associate(L => M%lev(lv))
         vol = L%h**3
         do b = 1, L%nb
            call cm_key_xyz(L%key(b), xyz)
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                     wv = vol * cell_weight(L, b, i, j, k)
                     s_loc(1) = s_loc(1) + wv * lp(lv)%a(i,j,k,b)**2
                     x(1) = (dble(NB*xyz(1) + i) + 0.5d0) * L%h / M%boxlen_eff
                     x(2) = (dble(NB*xyz(2) + j) + 0.5d0) * L%h / M%boxlen_eff
                     x(3) = (dble(NB*xyz(3) + k) + 0.5d0) * L%h / M%boxlen_eff
                     p(lv)%a(i,j,k,b) = cos(TWOPI_DP*(x(1) + 2.0d0*x(2) - x(3))) + 0.3d0*sin(TWOPI_DP*(3.0d0*x(1) - x(2)))
                     q(lv)%a(i,j,k,b) = sin(TWOPI_DP*(2.0d0*x(1) - x(2) + x(3))) - 0.4d0*cos(TWOPI_DP*(x(2) + 2.0d0*x(3)))
                  end do
               end do
            end do
         end do
       end associate
    end do
    call apply_l(M, p, lp)
    call apply_l(M, q, lq)
    do lv = M%base, M%top
       associate(L => M%lev(lv))
         vol = L%h**3
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                     wv = vol * cell_weight(L, b, i, j, k)
                     s_loc(2) = s_loc(2) + wv * q(lv)%a(i,j,k,b) * lp(lv)%a(i,j,k,b)
                     s_loc(3) = s_loc(3) + wv * p(lv)%a(i,j,k,b) * lq(lv)%a(i,j,k,b)
                  end do
               end do
            end do
         end do
       end associate
    end do
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(s_loc, s_glob, 4, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
    call MPI_ALLREDUCE(vol_loc, vol_glob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
#else
    s_glob = s_loc
    vol_glob = vol_loc
#endif
    vol_exact = M%boxlen_eff**3
    lin_defect = abs(vol_glob - vol_exact) / vol_exact
    null_defect = sqrt(max(0.0d0, s_glob(1)) / vol_exact) * M%lev(M%top)%h**2
    herm_err = abs(s_glob(2) - s_glob(3)) / max(1.0d0, abs(s_glob(2)), abs(s_glob(3)))
    call free_level_pad(M, p)
    call free_level_pad(M, q)
    call free_level_pad(M, lp)
    call free_level_pad(M, lq)
  end subroutine mesh_audit

  ! ================================================================
  ! Building distributed 8^3 block mesh from RAMSES AMR tree
  ! ================================================================
  subroutine build_cover_from_children(M, lv)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv
    integer :: ns, i, j, k, b, o, ox, oy, oz, ox2, oy2, oz2, info
    integer, parameter :: AT(0:3) = [-1, 0, 4, 8]
    integer(int64), allocatable :: send_k(:), recv_k(:)
    integer, allocatable :: send_dst(:)
    real(dp), allocatable :: mk(:,:,:,:)
    integer :: nr, p_idx

    associate(PL => M%lev(lv))
      if (.not. allocated(PL%cv)) allocate(PL%cv(max(PL%nb, 1)))
      PL%cv = 0_int64
      if (lv >= M%top) return
      associate(CL => M%lev(lv + 1))
        ns = CL%nb
        allocate(send_k(max(ns, 1)), send_dst(max(ns, 1)))
        do i = 1, ns
           send_k(i) = CL%key(i)
           send_dst(i) = owner_of(PL%cut, M%nrank, ishft(CL%key(i), -3))
        end do
        call route_i64(M, send_k, send_dst, ns, recv_k, nr)
        deallocate(send_k, send_dst)
        allocate(mk(LO:HI, LO:HI, LO:HI, max(PL%nb, 1)))
        mk = 0.0d0
        do i = 1, nr
           p_idx = find_key(PL%key, PL%nb, ishft(recv_k(i), -3))
           if (p_idx < 0) error stop 'fdm_fine_wave: child block lacks parent block'
           o = int(iand(recv_k(i), 7_int64))
           ox = 4 * iand(o, 1)
           oy = 4 * iand(ishft(o, -1), 1)
           oz = 4 * ishft(o, -2)
           mk(ox:ox+3, oy:oy+3, oz:oz+3, p_idx) = 1.0d0
        end do
        if (allocated(recv_k)) deallocate(recv_k)
        call cm_exchange(M, lv, mk, CM_A1)
        !$omp parallel do private(ox,oy,oz,ox2,oy2,oz2) schedule(static) if(PL%nb >= 16)
        do b = 1, PL%nb
           PL%cv(b) = 0_int64
           do oz = 0, 3
              oz2 = AT(oz)
              do oy = 0, 3
                 oy2 = AT(oy)
                 do ox = 0, 3
                    ox2 = AT(ox)
                    if (mk(ox2, oy2, oz2, b) > 0.5d0) then
                       PL%cv(b) = ibset(PL%cv(b), ox + 4*oy + 16*oz)
                    end if
                 end do
              end do
           end do
        end do
        !$omp end parallel do
        deallocate(mk)
      end associate
    end associate
  end subroutine build_cover_from_children

  subroutine gather_global_unique_keys(M, loc_keys, n_loc, glob_keys, n_glob)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    integer(int64), intent(in) :: loc_keys(:)
    integer, intent(in) :: n_loc
    integer(int64), allocatable, intent(out) :: glob_keys(:)
    integer, intent(out) :: n_glob
    integer, allocatable :: rcounts(:), displs(:)
    integer(int64), allocatable :: loc_uniq(:), all_k(:)
    integer :: n_lu, tot, r, info

    allocate(loc_uniq(max(n_loc, 1)))
    if (n_loc > 0) loc_uniq(1:n_loc) = loc_keys(1:n_loc)
    call sort_unique_i64(loc_uniq, n_loc, n_lu)
#ifndef WITHOUTMPI
    allocate(rcounts(0:M%nrank-1), displs(0:M%nrank-1))
    call MPI_ALLGATHER(n_lu, 1, MPI_INTEGER, rcounts, 1, MPI_INTEGER, M%comm, info)
    displs(0) = 0
    do r = 1, M%nrank - 1
       displs(r) = displs(r - 1) + rcounts(r - 1)
    end do
    tot = displs(M%nrank - 1) + rcounts(M%nrank - 1)
    allocate(all_k(max(tot, 1)))
    call MPI_ALLGATHERV(loc_uniq, n_lu, MPI_INTEGER8, all_k, rcounts, displs, MPI_INTEGER8, M%comm, info)
    call sort_unique_i64(all_k, tot, n_glob)
    allocate(glob_keys(max(n_glob, 1)))
    if (n_glob > 0) glob_keys(1:n_glob) = all_k(1:n_glob)
    deallocate(rcounts, displs, all_k)
#else
    n_glob = n_lu
    allocate(glob_keys(max(n_glob, 1)))
    if (n_glob > 0) glob_keys(1:n_glob) = loc_uniq(1:n_glob)
#endif
    deallocate(loc_uniq)
  end subroutine gather_global_unique_keys

  subroutine build_level_from_glob_keys(M, lv, glob_keys, n_glob, n_side, boxlen_eff)
    type(fine_mesh_t), intent(inout) :: M
    integer, intent(in) :: lv, n_glob, n_side
    integer(int64), intent(in) :: glob_keys(:)
    real(dp), intent(in) :: boxlen_eff
    integer(int64) :: i0, i1
    integer :: r

    associate(L => M%lev(lv))
      call level_free(L)
      L%n = n_side
      L%bps = n_side / NB
      L%h = boxlen_eff / dble(n_side)
      L%nb_all = int(n_glob, int64)
      allocate(L%cut(0:M%nrank))
      L%cut = KEY_INF
      do r = 0, M%nrank - 1
         i0 = first_of(L%nb_all, M%nrank, r)
         if (i0 < L%nb_all) L%cut(r) = glob_keys(int(i0) + 1)
      end do
      i0 = first_of(L%nb_all, M%nrank, M%me)
      i1 = first_of(L%nb_all, M%nrank, M%me + 1)
      L%nb = int(i1 - i0)
      allocate(L%key(max(L%nb, 1)), L%cv(max(L%nb, 1)))
      L%cv = 0_int64
      if (L%nb > 0) L%key(1:L%nb) = glob_keys(int(i0)+1 : int(i1))
      allocate(L%psi_re(LO:HI, LO:HI, LO:HI, max(L%nb, 1)))
      allocate(L%psi_im(LO:HI, LO:HI, LO:HI, max(L%nb, 1)))
      allocate(L%phi(LO:HI, LO:HI, LO:HI, max(L%nb, 1)))
      L%psi_re = 0.0d0; L%psi_im = 0.0d0; L%phi = 0.0d0
    end associate
  end subroutine build_level_from_glob_keys

  subroutine finalize_topology(M)
    type(fine_mesh_t), intent(inout) :: M
    integer :: lv, b, p(3), c(3), d, n_glob_p, n_side_c, side_c, bx, by, bz, n_raw, n_uniq
    integer(int64) :: pk, k
    integer, allocatable :: have(:)
    integer(int64), allocatable :: send_k(:), recv_k(:), glob_bkeys(:)
    integer, allocatable :: send_dst(:)
    integer :: nr, ns, idx

    ! Build uniform coarse multigrid levels below M%base down to n_side = 8 (bps = 1)
    M%mg_low = M%base
    do while (M%mg_low > 1)
       n_side_c = M%lev(M%mg_low)%n
       if (n_side_c <= NB .or. modulo(n_side_c, 2*NB) /= 0) exit
       M%mg_low = M%mg_low - 1
       n_side_c = n_side_c / 2
       side_c = n_side_c / NB
       allocate(glob_bkeys(side_c*side_c*side_c))
       n_raw = 0
       do bz = 0, side_c - 1
          do by = 0, side_c - 1
             do bx = 0, side_c - 1
                n_raw = n_raw + 1
                glob_bkeys(n_raw) = cm_key(bx, by, bz)
             end do
          end do
       end do
       call sort_unique_i64(glob_bkeys, n_raw, n_uniq)
       call build_level_from_glob_keys(M, M%mg_low, glob_bkeys, n_uniq, n_side_c, M%boxlen_eff)
       deallocate(glob_bkeys)
    end do
    do lv = M%mg_low, M%base
       allocate(have(max(M%lev(lv)%nb, 1)))
       have = ALL_DIRS
       call link_ghosts(M, M%lev(lv), have)
       deallocate(have)
       if (lv < M%base) then
          M%lev(lv)%cv = -1_int64   ! all 64 octants covered by uniform finer level
       end if
       if (lv > M%mg_low) call link_parents(M, lv)
    end do

    ! For fine levels, temporarily build all-neighbor-less have=0 to run build_cover_from_children safely
    do lv = M%base + 1, M%top
       associate(L => M%lev(lv))
         allocate(have(max(L%nb, 1)))
         have = 0
         call link_ghosts(M, L, have)
         deallocate(have)
       end associate
    end do

    ! Populate parent cv masks bottom-up (requires parent gh, already built on base; update fine gh as we go)
    do lv = M%base, M%top - 1
       call build_cover_from_children(M, lv)
       ! Update child gh using parent cv (via oct_have)
       associate(PL => M%lev(lv), CL => M%lev(lv + 1))
         call link_free(CL%gh)
         deallocate(CL%nbr, CL%open)
         allocate(have(max(CL%nb, 1)))
         ! Query parent's oct_have for each child block
         ns = PL%nb * 8
         allocate(send_k(max(ns, 1)), send_dst(max(ns, 1)))
         ! Pack (key, oct_have) using route_records_dp
         block
           real(dp), allocatable :: sdat(:,:), rdat(:,:)
           integer :: cnt, o, own, pos
           cnt = 0
           do b = 1, PL%nb
              do o = 0, 7
                 if (.not. btest(PL%cv(b), cm_oct_bit(iand(o,1), iand(ishft(o,-1),1), ishft(o,-2)))) cycle
                 cnt = cnt + 1
              end do
           end do
           deallocate(send_k, send_dst)
           allocate(send_k(max(cnt, 1)), send_dst(max(cnt, 1)), sdat(1, max(cnt, 1)))
           pos = 0
           do b = 1, PL%nb
              do o = 0, 7
                 if (.not. btest(PL%cv(b), cm_oct_bit(iand(o,1), iand(ishft(o,-1),1), ishft(o,-2)))) cycle
                 pos = pos + 1
                 k = ior(ishft(PL%key(b), 3), int(o, int64))
                 send_k(pos) = k
                 send_dst(pos) = owner_of(CL%cut, M%nrank, k)
                 sdat(1, pos) = dble(oct_have(PL%cv(b), o))
              end do
           end do
           call route_records_dp(M, send_k, sdat, send_dst, cnt, 1, recv_k, rdat, nr)
           have = -1
           do idx = 1, nr
              b = find_key(CL%key, CL%nb, recv_k(idx))
              if (b < 0) error stop 'fdm_fine_wave: oct_have target block missing'
              have(b) = nint(rdat(1, idx))
           end do
           if (any(have(1:CL%nb) < 0)) error stop 'fdm_fine_wave: fine block missing parent oct_have'
           deallocate(send_k, send_dst, sdat, recv_k, rdat)
         end block
         call link_ghosts(M, CL, have)
         deallocate(have)
         call link_parents(M, lv + 1)
       end associate
    end do
    call find_borders(M)
  end subroutine finalize_topology

  subroutine fdm_fine_rebuild_from_ramses(force, skip_psi_sync)
    use amr_commons
    use poisson_commons, only: psi_re, psi_im
    use fdm_commons, only: fdm_fine_topology_ver
#include "amr_index.h"
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    logical, intent(in), optional :: force, skip_psi_sync
    logical :: do_force, do_skip_psi
    integer :: lv, i, ind, igrid, icell, nx_loc, n_side, g(3), b_xyz(3), sub_xyz(3)
    integer :: n_loc, n_glob, pos, r, info, own, n_fine_loc, n_fine_glob
    integer :: need_loc, need_glob
    real(dp) :: skip_loc(3), scale_l, scale_lvl
    integer(int64) :: k
    integer(int64), allocatable :: loc_keys(:), glob_keys(:), sk(:), rk(:)
    integer, allocatable :: dst(:), sbuf_i(:,:), rbuf_i(:,:)
    integer, allocatable :: ppos(:)
    integer, allocatable :: sc4(:), rc4(:), sd4(:), rd4(:)

    do_force = .false.
    if (present(force)) do_force = force
    do_skip_psi = .false.
    if (present(skip_psi_sync)) do_skip_psi = skip_psi_sync

    need_loc = 0
    if (do_force .or. .not. g_mesh%initialized .or. &
         g_mesh%cached_epoch /= amr_mesh_epoch + fdm_fine_topology_ver) then
       need_loc = 1
    else
       do lv = levelmin, nlevelmax
          if (g_mesh%cached_ngrid(lv) /= active(lv)%ngrid) then
             need_loc = 1
             exit
          end if
          if (active(lv)%ngrid > 0) then
             if (g_mesh%cached_first_igrid(lv) /= active(lv)%igrid(1)) then
                need_loc = 1
                exit
             end if
          end if
       end do
    end if
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(need_loc, need_glob, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, info)
#else
    need_glob = need_loc
#endif
    if (need_glob == 0) return

#ifndef WITHOUTMPI
    g_mesh%comm = MPI_COMM_WORLD
    call MPI_COMM_RANK(MPI_COMM_WORLD, g_mesh%me, info)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, g_mesh%nrank, info)
#else
    g_mesh%comm = 0
    g_mesh%me = 0
    g_mesh%nrank = 1
#endif
    nx_loc = icoarse_max - icoarse_min + 1
    skip_loc = [dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)]
    scale_l = boxlen / dble(nx_loc)
    if (2**levelmin < NB) error stop 'fdm_fine_wave: levelmin must be >= 3 (at least 8 base cells per side)'

    do lv = 1, MAX_LEV
       call level_free(g_mesh%lev(lv))
    end do
    g_mesh%base = levelmin
    g_mesh%first_wave = levelmin + fdm_fluid_levels
    g_mesh%boxlen_eff = scale_l
    g_mesh%top = levelmin
    do lv = levelmin + 1, nlevelmax
       n_fine_loc = active(lv)%ngrid
#ifndef WITHOUTMPI
       call MPI_ALLREDUCE(n_fine_loc, n_fine_glob, 1, MPI_INTEGER, MPI_SUM, g_mesh%comm, info)
#else
       n_fine_glob = n_fine_loc
#endif
       if (n_fine_glob > 0) g_mesh%top = lv
    end do

    do lv = g_mesh%base, g_mesh%top
       n_side = 2**lv
       scale_lvl = 2.0d0**(lv - 1)
       allocate(loc_keys(max(active(lv)%ngrid, 1)))
       n_loc = 0
       do i = 1, active(lv)%ngrid
          igrid = active(lv)%igrid(i)
          g(1) = nint((xg(igrid, 1) - skip_loc(1)) * scale_lvl - 0.5d0)
          g(2) = nint((xg(igrid, 2) - skip_loc(2)) * scale_lvl - 0.5d0)
          g(3) = nint((xg(igrid, 3) - skip_loc(3)) * scale_lvl - 0.5d0)
          b_xyz = g / 4
          n_loc = n_loc + 1
          loc_keys(n_loc) = cm_key(b_xyz(1), b_xyz(2), b_xyz(3))
       end do
       call gather_global_unique_keys(g_mesh, loc_keys, n_loc, glob_keys, n_glob)
       deallocate(loc_keys)
       call build_level_from_glob_keys(g_mesh, lv, glob_keys, n_glob, n_side, scale_l)
       deallocate(glob_keys)

       ! Build scatter/gather map between RAMSES active(lv) cells and owning block ranks
       associate(L => g_mesh%lev(lv), rm => g_mesh%lev(lv)%rmap)
         call rmap_free(rm)
         rm%nsend = active(lv)%ngrid * twotondim
         allocate(rm%scount(0:g_mesh%nrank-1), rm%rcount(0:g_mesh%nrank-1))
         allocate(rm%sdispl(0:g_mesh%nrank-1), rm%rdispl(0:g_mesh%nrank-1))
         allocate(rm%l_scount(0:g_mesh%nrank-1), rm%l_rcount(0:g_mesh%nrank-1))
         allocate(rm%l_sdispl(0:g_mesh%nrank-1), rm%l_rdispl(0:g_mesh%nrank-1))
         allocate(ppos(0:g_mesh%nrank-1))
         rm%scount = 0; rm%l_scount = 0
         allocate(dst(max(rm%nsend, 1)))
         pos = 0
         do i = 1, active(lv)%ngrid
            igrid = active(lv)%igrid(i)
            g(1) = nint((xg(igrid, 1) - skip_loc(1)) * scale_lvl - 0.5d0)
            g(2) = nint((xg(igrid, 2) - skip_loc(2)) * scale_lvl - 0.5d0)
            g(3) = nint((xg(igrid, 3) - skip_loc(3)) * scale_lvl - 0.5d0)
            b_xyz = g / 4
            k = cm_key(b_xyz(1), b_xyz(2), b_xyz(3))
            own = owner_of(L%cut, g_mesh%nrank, k)
            do ind = 1, twotondim
               pos = pos + 1
               dst(pos) = own
               rm%scount(own) = rm%scount(own) + 1
               if (son(ICELL_OF(igrid, ind)) == 0) rm%l_scount(own) = rm%l_scount(own) + 1
            end do
         end do
         rm%sdispl(0) = 0; rm%l_sdispl(0) = 0
         do r = 1, g_mesh%nrank - 1
            rm%sdispl(r) = rm%sdispl(r - 1) + rm%scount(r - 1)
            rm%l_sdispl(r) = rm%l_sdispl(r - 1) + rm%l_scount(r - 1)
         end do
         rm%nleaf_send = rm%l_sdispl(g_mesh%nrank - 1) + rm%l_scount(g_mesh%nrank - 1)
         allocate(rm%r_cell(max(rm%nsend, 1)), sk(max(rm%nsend, 1)), sbuf_i(3, max(rm%nsend, 1)))
         allocate(rm%leaf_cell(max(rm%nleaf_send, 1)))
         ppos = rm%sdispl
         do i = 1, active(lv)%ngrid
            igrid = active(lv)%igrid(i)
            g(1) = nint((xg(igrid, 1) - skip_loc(1)) * scale_lvl - 0.5d0)
            g(2) = nint((xg(igrid, 2) - skip_loc(2)) * scale_lvl - 0.5d0)
            g(3) = nint((xg(igrid, 3) - skip_loc(3)) * scale_lvl - 0.5d0)
            b_xyz = g / 4
            sub_xyz = modulo(g, 4)
            k = cm_key(b_xyz(1), b_xyz(2), b_xyz(3))
            own = owner_of(L%cut, g_mesh%nrank, k)
            do ind = 1, twotondim
               icell = ICELL_OF(igrid, ind)
               ppos(own) = ppos(own) + 1
               pos = ppos(own)
               rm%r_cell(pos) = icell
               sk(pos) = k
               sbuf_i(1, pos) = 2*sub_xyz(1) + ibits(ind - 1, 0, 1)
               sbuf_i(2, pos) = 2*sub_xyz(2) + ibits(ind - 1, 1, 1)
               sbuf_i(3, pos) = 2*sub_xyz(3) + ibits(ind - 1, 2, 1)
            end do
         end do
#ifndef WITHOUTMPI
         call MPI_ALLTOALL(rm%scount, 1, MPI_INTEGER, rm%rcount, 1, MPI_INTEGER, g_mesh%comm, info)
         call MPI_ALLTOALL(rm%l_scount, 1, MPI_INTEGER, rm%l_rcount, 1, MPI_INTEGER, g_mesh%comm, info)
#else
         rm%rcount = rm%scount
         rm%l_rcount = rm%l_scount
#endif
         rm%rdispl(0) = 0; rm%l_rdispl(0) = 0
         do r = 1, g_mesh%nrank - 1
            rm%rdispl(r) = rm%rdispl(r - 1) + rm%rcount(r - 1)
            rm%l_rdispl(r) = rm%l_rdispl(r - 1) + rm%l_rcount(r - 1)
         end do
         rm%nrecv = rm%rdispl(g_mesh%nrank - 1) + rm%rcount(g_mesh%nrank - 1)
         rm%nleaf_recv = rm%l_rdispl(g_mesh%nrank - 1) + rm%l_rcount(g_mesh%nrank - 1)
         if (rm%nrecv /= L%nb * NB3) then
            write(*,'(A,I4,A,I4,A,I10,A,I10)') 'FATAL fdm_fine_wave: incomplete 8^3 block on rank ', &
                 g_mesh%me, ' level ', lv, ' got ', rm%nrecv, ' expected ', L%nb * NB3
            error stop 'fdm_fine_wave: incomplete RAMSES block coverage (check 4^3 octant closure)'
         end if
         allocate(rk(max(rm%nrecv, 1)), rbuf_i(3, max(rm%nrecv, 1)))
#ifndef WITHOUTMPI
         call MPI_ALLTOALLV(sk, rm%scount, rm%sdispl, MPI_INTEGER8, &
              rk, rm%rcount, rm%rdispl, MPI_INTEGER8, g_mesh%comm, info)
         allocate(sc4(0:g_mesh%nrank-1), rc4(0:g_mesh%nrank-1), sd4(0:g_mesh%nrank-1), rd4(0:g_mesh%nrank-1))
         sc4 = 3*rm%scount; rc4 = 3*rm%rcount; sd4 = 3*rm%sdispl; rd4 = 3*rm%rdispl
         call MPI_ALLTOALLV(sbuf_i, sc4, sd4, MPI_INTEGER, &
              rbuf_i, rc4, rd4, MPI_INTEGER, g_mesh%comm, info)
         deallocate(sc4, rc4, sd4, rd4)
#else
         if (rm%nsend > 0) then
            rk(1:rm%nsend) = sk(1:rm%nsend)
            rbuf_i(:, 1:rm%nsend) = sbuf_i(:, 1:rm%nsend)
         end if
#endif
         allocate(rm%b_idx(max(rm%nrecv, 1)), rm%b_ix(max(rm%nrecv, 1)))
         allocate(rm%b_iy(max(rm%nrecv, 1)), rm%b_iz(max(rm%nrecv, 1)))
         do i = 1, rm%nrecv
            rm%b_idx(i) = find_key(L%key, L%nb, rk(i))
            if (rm%b_idx(i) < 0) error stop 'fdm_fine_wave: rmap key lookup failed'
            rm%b_ix(i) = rbuf_i(1, i)
            rm%b_iy(i) = rbuf_i(2, i)
            rm%b_iz(i) = rbuf_i(3, i)
         end do
         ! Leaf-only compact map (same ordering within each owner bucket)
         allocate(rm%l_bidx(max(rm%nleaf_recv, 1)), rm%l_bix(max(rm%nleaf_recv, 1)))
         allocate(rm%l_biy(max(rm%nleaf_recv, 1)), rm%l_biz(max(rm%nleaf_recv, 1)))
         ppos = rm%l_sdispl
         block
           integer, allocatable :: lsend_i(:,:), lrecv_i(:,:)
           integer(int64), allocatable :: lsk(:), lrk(:)
           integer :: j_idx, ic
           allocate(lsend_i(3, max(rm%nleaf_send, 1)), lsk(max(rm%nleaf_send, 1)))
           do r = 0, g_mesh%nrank - 1
              do j_idx = rm%sdispl(r) + 1, rm%sdispl(r) + rm%scount(r)
                 ic = rm%r_cell(j_idx)
                 if (son(ic) /= 0) cycle
                 ppos(r) = ppos(r) + 1
                 pos = ppos(r)
                 rm%leaf_cell(pos) = ic
                 lsk(pos) = sk(j_idx)
                 lsend_i(:, pos) = sbuf_i(:, j_idx)
              end do
           end do
           allocate(lrecv_i(3, max(rm%nleaf_recv, 1)), lrk(max(rm%nleaf_recv, 1)))
#ifndef WITHOUTMPI
           call MPI_ALLTOALLV(lsk, rm%l_scount, rm%l_sdispl, MPI_INTEGER8, &
                lrk, rm%l_rcount, rm%l_rdispl, MPI_INTEGER8, g_mesh%comm, info)
           allocate(sc4(0:g_mesh%nrank-1), rc4(0:g_mesh%nrank-1), sd4(0:g_mesh%nrank-1), rd4(0:g_mesh%nrank-1))
           sc4 = 3*rm%l_scount; rc4 = 3*rm%l_rcount; sd4 = 3*rm%l_sdispl; rd4 = 3*rm%l_rdispl
           call MPI_ALLTOALLV(lsend_i, sc4, sd4, MPI_INTEGER, &
                lrecv_i, rc4, rd4, MPI_INTEGER, g_mesh%comm, info)
           deallocate(sc4, rc4, sd4, rd4)
#else
           if (rm%nleaf_send > 0) then
              lrk(1:rm%nleaf_send) = lsk(1:rm%nleaf_send)
              lrecv_i(:, 1:rm%nleaf_send) = lsend_i(:, 1:rm%nleaf_send)
           end if
#endif
           do i = 1, rm%nleaf_recv
              rm%l_bidx(i) = find_key(L%key, L%nb, lrk(i))
              rm%l_bix(i) = lrecv_i(1, i)
              rm%l_biy(i) = lrecv_i(2, i)
              rm%l_biz(i) = lrecv_i(3, i)
           end do
           deallocate(lsend_i, lrecv_i, lsk, lrk)
         end block
         deallocate(dst, ppos, sk, rk, sbuf_i, rbuf_i)
       end associate
    end do

    call finalize_topology(g_mesh)
    if (g_mesh%n_zoom > 0) call zoom_update_bounds(g_mesh)
    g_mesh%initialized = .true.
    g_mesh%cached_epoch = amr_mesh_epoch + fdm_fine_topology_ver
    g_mesh%cached_ngrid = -1
    g_mesh%cached_first_igrid = -1
    do lv = levelmin, nlevelmax
       g_mesh%cached_ngrid(lv) = active(lv)%ngrid
       if (active(lv)%ngrid > 0) g_mesh%cached_first_igrid(lv) = active(lv)%igrid(1)
    end do
    if (.not. do_skip_psi .and. allocated(psi_re) .and. allocated(psi_im)) then
       do lv = g_mesh%base, g_mesh%top
          call sync_scalar_to_block(g_mesh, lv, psi_re, g_mesh%lev(lv)%psi_re, .false.)
          call sync_scalar_to_block(g_mesh, lv, psi_im, g_mesh%lev(lv)%psi_im, .false.)
       end do
    end if
  end subroutine fdm_fine_rebuild_from_ramses

  ! ================================================================
  ! RAMSES <-> Block mesh field synchronization
  ! ================================================================
  subroutine sync_scalar_to_block(M, lv, src_arr, dst_field, leaf_only)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: src_arr(:)
    real(dp), intent(inout) :: dst_field(LO:HI, LO:HI, LO:HI, *)
    logical, intent(in) :: leaf_only
    real(dp), allocatable :: sb(:), rb(:)
    integer :: i, info

    associate(rm => M%lev(lv)%rmap)
      if (leaf_only) then
         allocate(sb(max(rm%nleaf_send, 1)), rb(max(rm%nleaf_recv, 1)))
         do i = 1, rm%nleaf_send
            sb(i) = src_arr(rm%leaf_cell(i))
         end do
#ifndef WITHOUTMPI
         call MPI_ALLTOALLV(sb, rm%l_scount, rm%l_sdispl, MPI_DOUBLE_PRECISION, &
              rb, rm%l_rcount, rm%l_rdispl, MPI_DOUBLE_PRECISION, M%comm, info)
#else
         if (rm%nleaf_send > 0) rb(1:rm%nleaf_send) = sb(1:rm%nleaf_send)
#endif
         do i = 1, rm%nleaf_recv
            dst_field(rm%l_bix(i), rm%l_biy(i), rm%l_biz(i), rm%l_bidx(i)) = rb(i)
         end do
         deallocate(sb, rb)
      else
         allocate(sb(max(rm%nsend, 1)), rb(max(rm%nrecv, 1)))
         do i = 1, rm%nsend
            sb(i) = src_arr(rm%r_cell(i))
         end do
#ifndef WITHOUTMPI
         call MPI_ALLTOALLV(sb, rm%scount, rm%sdispl, MPI_DOUBLE_PRECISION, &
              rb, rm%rcount, rm%rdispl, MPI_DOUBLE_PRECISION, M%comm, info)
#else
         if (rm%nsend > 0) rb(1:rm%nsend) = sb(1:rm%nsend)
#endif
         do i = 1, rm%nrecv
            dst_field(rm%b_ix(i), rm%b_iy(i), rm%b_iz(i), rm%b_idx(i)) = rb(i)
         end do
         deallocate(sb, rb)
      end if
    end associate
  end subroutine sync_scalar_to_block

  subroutine sync_scalar_from_block(M, lv, src_field, dst_arr)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: lv
    real(dp), intent(in) :: src_field(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: dst_arr(:)
    real(dp), allocatable :: sb(:), rb(:)
    integer :: i, info

    associate(rm => M%lev(lv)%rmap)
      allocate(sb(max(rm%nrecv, 1)), rb(max(rm%nsend, 1)))
      do i = 1, rm%nrecv
         sb(i) = src_field(rm%b_ix(i), rm%b_iy(i), rm%b_iz(i), rm%b_idx(i))
      end do
#ifndef WITHOUTMPI
      call MPI_ALLTOALLV(sb, rm%rcount, rm%rdispl, MPI_DOUBLE_PRECISION, &
           rb, rm%scount, rm%sdispl, MPI_DOUBLE_PRECISION, M%comm, info)
#else
      if (rm%nrecv > 0) rb(1:rm%nrecv) = sb(1:rm%nrecv)
#endif
      do i = 1, rm%nsend
         dst_arr(rm%r_cell(i)) = rb(i)
      end do
      deallocate(sb, rb)
    end associate
  end subroutine sync_scalar_from_block

  subroutine fdm_fine_sync_from_ramses(leaf_only)
    use poisson_commons, only: psi_re, psi_im
    logical, intent(in), optional :: leaf_only
    logical :: leaf_flag
    integer :: lv
    leaf_flag = .true.
    if (present(leaf_only)) leaf_flag = leaf_only
    call fdm_fine_rebuild_from_ramses(.false., .true.)
    do lv = g_mesh%base, g_mesh%top
       call sync_scalar_to_block(g_mesh, lv, psi_re, g_mesh%lev(lv)%psi_re, leaf_flag)
       call sync_scalar_to_block(g_mesh, lv, psi_im, g_mesh%lev(lv)%psi_im, leaf_flag)
    end do
  end subroutine fdm_fine_sync_from_ramses

  subroutine fdm_fine_sync_phi_from_ramses()
    use poisson_commons, only: phi
    integer :: lv
    call fdm_fine_rebuild_from_ramses()
    do lv = g_mesh%base, g_mesh%top
       call sync_scalar_to_block(g_mesh, lv, phi, g_mesh%lev(lv)%phi, .true.)
    end do
  end subroutine fdm_fine_sync_phi_from_ramses

  subroutine fdm_fine_sync_to_ramses(restrict_parents)
    use poisson_commons, only: psi_re, psi_im
    logical, intent(in), optional :: restrict_parents
    logical :: do_rest
    integer :: lv, b, i, j, k
    real(dp), allocatable :: z_re(:,:,:,:), z_im(:,:,:,:)
    do_rest = .true.
    if (present(restrict_parents)) do_rest = restrict_parents
    if (do_rest) then
       if (g_mesh%first_wave > g_mesh%base) then
          do lv = g_mesh%top, g_mesh%first_wave + 1, -1
             call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_re, g_mesh%lev(lv - 1)%psi_re)
             call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_im, g_mesh%lev(lv - 1)%psi_im)
          end do
          if (g_mesh%top >= g_mesh%first_wave) then
             lv = g_mesh%first_wave - 1
             associate(LL => g_mesh%lev(lv))
               allocate(z_re(LO:HI, LO:HI, LO:HI, max(LL%nb, 1)))
               allocate(z_im(LO:HI, LO:HI, LO:HI, max(LL%nb, 1)))
               z_re = 0.0d0; z_im = 0.0d0
               call cm_restrict_centre_pad(g_mesh, g_mesh%first_wave, g_mesh%lev(g_mesh%first_wave)%psi_re, z_re)
               call cm_restrict_centre_pad(g_mesh, g_mesh%first_wave, g_mesh%lev(g_mesh%first_wave)%psi_im, z_im)
               do b = 1, LL%nb
                  if (LL%cv(b) == 0_int64) cycle
                  do k = 0, NB - 1
                     do j = 0, NB - 1
                        do i = 0, NB - 1
                           if (.not. is_leaf_cell(LL%cv(b), i, j, k)) then
                              LL%psi_re(i,j,k,b) = z_re(i,j,k,b)**2 + z_im(i,j,k,b)**2
                           end if
                        end do
                     end do
                  end do
               end do
               deallocate(z_re, z_im)
             end associate
          end if
          do lv = min(g_mesh%top, g_mesh%first_wave - 1), g_mesh%base + 1, -1
             call cm_restrict_inside(g_mesh, lv, g_mesh%lev(lv)%psi_re, g_mesh%lev(lv - 1)%psi_re)
             call cm_restrict_inside(g_mesh, lv, g_mesh%lev(lv)%psi_im, g_mesh%lev(lv - 1)%psi_im)
          end do
       else
          do lv = g_mesh%top, g_mesh%base + 1, -1
             call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_re, g_mesh%lev(lv - 1)%psi_re)
             call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_im, g_mesh%lev(lv - 1)%psi_im)
          end do
       end if
    end if
    do lv = g_mesh%base, g_mesh%top
       call sync_scalar_from_block(g_mesh, lv, g_mesh%lev(lv)%psi_re, psi_re)
       call sync_scalar_from_block(g_mesh, lv, g_mesh%lev(lv)%psi_im, psi_im)
       call make_virtual_fine_dp(psi_re(1), lv)
       call make_virtual_fine_dp(psi_im(1), lv)
    end do
  end subroutine fdm_fine_sync_to_ramses

  subroutine fdm_fine_init_from_ramses()
    use amr_commons, only: nrestart, levelmin, nlevelmax, numbtot, static
    integer :: lv
    g_step_valid = .false.
    call fdm_fine_rebuild_from_ramses(.true., .false.)
    if (nrestart > 0 .and. g_mesh%top < nlevelmax .and. .not. static) then
       call fdm_fine_clear_pending_flags()
       do lv = nlevelmax - 1, levelmin, -1
          if (numbtot(1, lv) == 0) cycle
          call flag_fine(lv, 2)
       end do
    end if
  end subroutine fdm_fine_init_from_ramses

  ! ================================================================
  ! Public time-stepping & diagnostics hooks
  ! ================================================================
  function fdm_fine_mass() result(m)
    real(dp) :: m
    if (.not. g_mesh%initialized) call fdm_fine_init_from_ramses()
    m = mesh_mass(g_mesh)
  end function fdm_fine_mass

  subroutine fdm_fine_totals(mass_out, kin_out, pot_out, rho_max_out, fast_out)
    use amr_parameters, only: fdm_nrefine_dB
    use fdm_commons, only: hbar_code
    real(dp), intent(out) :: mass_out, kin_out, pot_out, rho_max_out, fast_out
    if (.not. g_mesh%initialized) call fdm_fine_init_from_ramses()
    call mesh_totals(g_mesh, hbar_code, fdm_nrefine_dB, mass_out, kin_out, pot_out, rho_max_out, fast_out)
  end subroutine fdm_fine_totals

  function fdm_fine_dt(ilevel) result(dt_out)
    use amr_parameters, only: fdm_courant, fdm_split_order, boxlen, &
         fdm_direct_sink_gravity, fdm_sink_soft_code
    use amr_commons, only: cosmo, omega_m, aexp, sink, icoarse_min, icoarse_max, jcoarse_min, kcoarse_min
    use pm_commons, only: nsink, xsink, msink
    use fdm_commons, only: hbar_code
    use poisson_commons, only: phi
    use amr_commons, only: active, son, myid, ncoarse
#include "amr_index.h"
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer, intent(in) :: ilevel
    real(dp) :: dt_out, h_top, top_phi, top_phi_g, dt_base, fourpi
    real(dp) :: least_phi, least_phi_g, turn_phi, factG_bh, dt_bh, r2_bh, dx_bh(3), box_bh
    integer :: lv, i, j, k, b, ind, icell, info, comm_u, ks, js, d_bh
    logical :: mixed

    if (hbar_code <= 0.0d0) then
       dt_out = 1.0d30
       return
    end if
    if (cosmo) then
       fourpi = 1.5d0 * omega_m * aexp
    else
       fourpi = 2.0d0 * TWOPI_DP
    end if
    mixed = (g_mesh%initialized .and. g_mesh%first_wave > g_mesh%base)
    if (mixed .and. g_mesh%top < g_mesh%first_wave) then
       dt_out = fdm_courant * fluid_dt_max(g_mesh, hbar_code, fourpi)
       return
    end if
    top_phi = -1.0d300
    least_phi = -1.0d300
    if (g_mesh%initialized) then
       h_top = g_mesh%lev(g_mesh%top)%h
       comm_u = g_mesh%comm
       do lv = merge(g_mesh%first_wave, g_mesh%base, mixed), g_mesh%top
          associate(L => g_mesh%lev(lv))
            do b = 1, L%nb
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                        if (mixed) then
                           top_phi = max(top_phi, L%phi(i, j, k, b))
                           least_phi = max(least_phi, -L%phi(i, j, k, b))
                        else
                           top_phi = max(top_phi, abs(L%phi(i, j, k, b)))
                        end if
                     end do
                  end do
               end do
            end do
          end associate
       end do
    else
       h_top = (0.5d0**ilevel) * boxlen / dble(icoarse_max - icoarse_min + 1)
       comm_u = MPI_COMM_WORLD
       do lv = levelmin_local(), ilevel
          do ind = 1, twotondim
             do i = 1, active(lv)%ngrid
                icell = ICELL_OF(active(lv)%igrid(i), ind)
                if (son(icell) == 0) top_phi = max(top_phi, abs(phi(icell)))
             end do
          end do
       end do
    end if
    if (top_phi < -1.0d200) then; top_phi = 0.0d0; least_phi = 0.0d0; end if
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(top_phi, top_phi_g, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm_u, info)
    call MPI_ALLREDUCE(least_phi, least_phi_g, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm_u, info)
#else
    top_phi_g = top_phi
    least_phi_g = least_phi
#endif
    if (mixed) then
       turn_phi = 0.5d0 * (top_phi_g + least_phi_g)
    else
       turn_phi = top_phi_g
    end if
    dt_base = min(16.0d0 * h_top * h_top / (3.0d0 * PI_DP * hbar_code), &
                  TWOPI_DP * hbar_code / max(turn_phi, 1.0d-300))
    if (mixed) dt_base = min(dt_base, fluid_dt_max(g_mesh, hbar_code, fourpi))
    dt_out = fdm_courant * dt_base
    if (fdm_direct_sink_gravity .and. sink .and. nsink > 1) then
       factG_bh = fourpi / (2.0d0 * TWOPI_DP)
       box_bh = boxlen / dble(icoarse_max - icoarse_min + 1)
       do ks = 1, nsink - 1
          do js = ks + 1, nsink
             r2_bh = fdm_sink_soft_code * fdm_sink_soft_code
             do d_bh = 1, 3
                dx_bh(d_bh) = xsink(js, d_bh) - xsink(ks, d_bh)
                dx_bh(d_bh) = dx_bh(d_bh) - box_bh * dnint(dx_bh(d_bh) / box_bh)
                r2_bh = r2_bh + dx_bh(d_bh) * dx_bh(d_bh)
             end do
             dt_bh = 0.02d0 * sqrt((r2_bh**1.5d0) / max(factG_bh * (msink(ks) + msink(js)), 1.0d-300))
             dt_out = min(dt_out, dt_bh)
          end do
       end do
    end if
    if (fdm_split_order == 4) then
       dt_out = dt_out * (2.0d0 - 2.0d0**(1.0d0/3.0d0)) / (2.0d0**(1.0d0/3.0d0))
    end if
  end function fdm_fine_dt

  function levelmin_local() result(lmin)
    use amr_parameters, only: levelmin
    integer :: lmin
    lmin = levelmin
  end function levelmin_local

  subroutine fdm_fine_kick(dtau)
    use fdm_commons, only: hbar_code
    real(dp), intent(in) :: dtau
    real(dp) :: c_fac, t, co, si, re, im
    integer :: lv, b, i, j, k

    if (hbar_code <= 0.0d0 .or. dtau == 0.0d0) return
    call zoom_kick(g_mesh, dtau)
    c_fac = -dtau / hbar_code
    do lv = g_mesh%base, g_mesh%top
       associate(L => g_mesh%lev(lv))
         if (lv < g_mesh%first_wave) then
            !$omp parallel do private(k,j,i) schedule(static) if(L%nb >= 16)
            do b = 1, L%nb
               L%psi_im(:,:,:,b) = L%psi_im(:,:,:,b) - dtau * L%phi(:,:,:,b)
            end do
            !$omp end parallel do
         else
            !$omp parallel do private(k,j,i,t,co,si,re,im) schedule(static) if(L%nb >= 16)
            do b = 1, L%nb
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        t = c_fac * L%phi(i, j, k, b)
                        co = cos(t); si = sin(t)
                        re = L%psi_re(i, j, k, b)
                        im = L%psi_im(i, j, k, b)
                        L%psi_re(i, j, k, b) = re * co - im * si
                        L%psi_im(i, j, k, b) = re * si + im * co
                     end do
                  end do
               end do
            end do
            !$omp end parallel do
         end if
       end associate
    end do
  end subroutine fdm_fine_kick

  logical function ramses_has_non_sink_particles() result(has_ns)
    use amr_commons, only: active, levelmin, nlevelmax
    use pm_commons, only: pic, npart, headp, nextp, ptypep, PTYPE_SINK
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer :: lv, ig, ip, loc_f, all_f, info, comm_u
    loc_f = 0
    if (pic .and. npart > 0) then
       do lv = levelmin, nlevelmax
          do ig = 1, active(lv)%ngrid
             ip = headp(active(lv)%igrid(ig))
             do while (ip /= 0)
                if (ptypep(ip) /= PTYPE_SINK) then
                   loc_f = 1
                   exit
                end if
                ip = nextp(ip)
             end do
             if (loc_f /= 0) exit
          end do
          if (loc_f /= 0) exit
       end do
    end if
    all_f = loc_f
#ifndef WITHOUTMPI
    comm_u = merge(g_mesh%comm, MPI_COMM_WORLD, g_mesh%initialized)
    if (pic) call MPI_ALLREDUCE(loc_f, all_f, 1, MPI_INTEGER, MPI_MAX, comm_u, info)
#endif
    has_ns = (all_f /= 0)
  end function ramses_has_non_sink_particles

  subroutine fdm_fine_compute_forces(g_wave_sink_out, have_wave_sink, g_wave_only_out, s_ramp_in)
    use amr_commons, only: cosmo, omega_m, aexp, hydro, sink, &
         icoarse_min, jcoarse_min, kcoarse_min, myid
    use amr_parameters, only: fdm_composite_gravity, fdm_direct_sink_gravity, fdm_sink_soft_code
    use pm_commons, only: nsink, xsink, msink
    real(dp), allocatable, intent(out), optional :: g_wave_sink_out(:,:)
    logical, intent(out), optional :: have_wave_sink
    real(dp), allocatable, intent(out), optional :: g_wave_only_out(:,:)
    real(dp), intent(in), optional :: s_ramp_in
    real(dp) :: fourpi, skip_l(3), factG_bh, dvec(3), r2_bh, inv_r3, eps2_bh, s_ramp
    real(dp), allocatable :: xpts(:,:), mpts(:), gpts(:,:), gbh(:,:)
    integer :: npts, ks, js, d_i, rc
    logical :: pure_comp

    if (present(have_wave_sink)) have_wave_sink = .false.
    s_ramp = 1.0d0
    if (present(s_ramp_in)) s_ramp = s_ramp_in
    call fdm_fine_rebuild_from_ramses()
    pure_comp = fdm_composite_gravity .and. (.not. hydro) .and. (.not. ramses_has_non_sink_particles())
    if (.not. pure_comp) then
       call fdm_fine_sync_phi_from_ramses()
       return
    end if
    if (cosmo) then
       fourpi = 1.5d0 * omega_m * aexp
    else
       fourpi = 2.0d0 * TWOPI_DP
    end if
    npts = 0
    if (sink .and. nsink > 0) npts = nsink
    allocate(xpts(3, max(npts, 1)), mpts(max(npts, 1)), gpts(3, max(npts, 1)), gbh(3, max(npts, 1)))
    gpts = 0.0d0
    gbh = 0.0d0
    if (npts > 0) then
       skip_l = [dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)] * g_mesh%boxlen_eff
       do ks = 1, npts
          xpts(1, ks) = xsink(ks, 1) - skip_l(1)
          xpts(2, ks) = xsink(ks, 2) - skip_l(2)
          xpts(3, ks) = xsink(ks, 3) - skip_l(3)
          mpts(ks) = msink(ks)
       end do
    end if
    call compute_composite_forces_core(g_mesh, fourpi, npts, xpts, mpts, gpts, rc, s_ramp_in=s_ramp)
    g_epot_bhbh = 0.0d0
    if (fdm_direct_sink_gravity .and. npts > 1) then
       factG_bh = fourpi / (2.0d0 * TWOPI_DP)
       eps2_bh = fdm_sink_soft_code * fdm_sink_soft_code
       do ks = 1, npts - 1
          do js = ks + 1, npts
             r2_bh = eps2_bh
             do d_i = 1, 3
                dvec(d_i) = xpts(d_i, js) - xpts(d_i, ks)
                dvec(d_i) = dvec(d_i) - g_mesh%boxlen_eff * dnint(dvec(d_i) / g_mesh%boxlen_eff)
                r2_bh = r2_bh + dvec(d_i) * dvec(d_i)
             end do
             if (r2_bh > 0.0d0) then
                inv_r3 = factG_bh / (r2_bh * sqrt(r2_bh))
                gbh(1:3, ks) = gbh(1:3, ks) + (mpts(js) * inv_r3) * dvec(1:3)
                gbh(1:3, js) = gbh(1:3, js) - (mpts(ks) * inv_r3) * dvec(1:3)
                g_epot_bhbh = g_epot_bhbh - factG_bh * mpts(ks) * mpts(js) / sqrt(r2_bh)
             end if
          end do
       end do
    end if
    if (present(g_wave_only_out) .and. npts > 0) then
       allocate(g_wave_only_out(3, npts))
       g_wave_only_out = gpts(:, 1:npts)
    end if
    if (present(g_wave_sink_out) .and. npts > 0) then
       allocate(g_wave_sink_out(3, npts))
       g_wave_sink_out = gpts(:, 1:npts) + gbh(:, 1:npts)
       if (present(have_wave_sink)) have_wave_sink = .true.
    end if
    if (rc /= 0 .and. myid == 1) then
       write(*,'(A)') 'ERROR: fdm_fine_compute_forces composite Poisson failed'
       call clean_stop
    end if
    deallocate(xpts, mpts, gpts, gbh)
  end subroutine fdm_fine_compute_forces

  subroutine drift_direct_sinks(dtau)
    use amr_commons, only: active, levelmin, nlevelmax, icoarse_min, icoarse_max, jcoarse_min, kcoarse_min
    use amr_parameters, only: boxlen, fdm_sink_motion_mode
    use pm_commons, only: sink, nsink, xsink, vsink, msink, headp, nextp, idp, xp, vp, ptypep, PTYPE_SINK
    real(dp), intent(in) :: dtau
    real(dp) :: box_eff, skip_l(3), xcom(3), dr12(3), dv12(3), msum, rxy2, omega_z, dth, cth, sth
    real(dp) :: dxk, dyk, vxk, vyk
    integer :: ks, d_i, lv, ig, ip
    if (.not. sink .or. nsink <= 0 .or. dtau == 0.0d0) return
    box_eff = boxlen / dble(icoarse_max - icoarse_min + 1)
    skip_l = [dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)] * box_eff
    if (fdm_sink_motion_mode == 1) then
       vsink(1:nsink, 1:3) = 0.0d0
    else if (fdm_sink_motion_mode == 2 .and. nsink == 2) then
       msum = max(msink(1) + msink(2), 1.0d-300)
       do d_i = 1, 3
          dr12(d_i) = xsink(2, d_i) - xsink(1, d_i) - box_eff * dnint((xsink(2, d_i) - xsink(1, d_i)) / box_eff)
          dv12(d_i) = vsink(2, d_i) - vsink(1, d_i)
          xcom(d_i) = xsink(1, d_i) + (msink(2) / msum) * dr12(d_i)
       end do
       rxy2 = dr12(1)*dr12(1) + dr12(2)*dr12(2)
       omega_z = (dr12(1)*dv12(2) - dr12(2)*dv12(1)) / max(rxy2, 1.0d-300)
       dth = omega_z * dtau
       cth = cos(dth)
       sth = sin(dth)
       do ks = 1, 2
          dxk = xsink(ks, 1) - xcom(1) - box_eff * dnint((xsink(ks, 1) - xcom(1)) / box_eff)
          dyk = xsink(ks, 2) - xcom(2) - box_eff * dnint((xsink(ks, 2) - xcom(2)) / box_eff)
          vxk = vsink(ks, 1)
          vyk = vsink(ks, 2)
          xsink(ks, 1) = skip_l(1) + modulo(xcom(1) + cth * dxk - sth * dyk - skip_l(1), box_eff)
          xsink(ks, 2) = skip_l(2) + modulo(xcom(2) + sth * dxk + cth * dyk - skip_l(2), box_eff)
          vsink(ks, 1) = cth * vxk - sth * vyk
          vsink(ks, 2) = sth * vxk + cth * vyk
       end do
    else
       do ks = 1, nsink
          do d_i = 1, 3
             xsink(ks, d_i) = skip_l(d_i) + modulo(xsink(ks, d_i) + vsink(ks, d_i) * dtau - skip_l(d_i), box_eff)
          end do
       end do
    end if
    do lv = levelmin, nlevelmax
       do ig = 1, active(lv)%ngrid
          ip = headp(active(lv)%igrid(ig))
          do while (ip /= 0)
             if (ptypep(ip) == PTYPE_SINK) then
                ks = -idp(ip)
                if (ks >= 1 .and. ks <= nsink) then
                   xp(ip, 1:3) = xsink(ks, 1:3)
                   vp(ip, 1:3) = vsink(ks, 1:3)
                end if
             end if
             ip = nextp(ip)
          end do
       end do
    end do
  end subroutine drift_direct_sinks

  subroutine apply_wave_kick_to_sinks(dtau_half, g_wave_sink)
    use amr_commons, only: active, levelmin, nlevelmax
    use amr_parameters, only: fdm_sink_motion_mode
    use pm_commons, only: sink, nsink, vsink, headp, nextp, idp, vp, ptypep, PTYPE_SINK
    real(dp), intent(in) :: dtau_half
    real(dp), intent(in) :: g_wave_sink(3, *)
    integer :: ks, lv, ig, ip
    if (.not. sink .or. nsink <= 0 .or. dtau_half == 0.0d0) return
    if (fdm_sink_motion_mode /= 0) return
    do ks = 1, nsink
       vsink(ks, 1:3) = vsink(ks, 1:3) + dtau_half * g_wave_sink(1:3, ks)
    end do
    do lv = levelmin, nlevelmax
       do ig = 1, active(lv)%ngrid
          ip = headp(active(lv)%igrid(ig))
          do while (ip /= 0)
             if (ptypep(ip) == PTYPE_SINK) then
                ks = -idp(ip)
                if (ks >= 1 .and. ks <= nsink) then
                   vp(ip, 1:3) = vp(ip, 1:3) + dtau_half * g_wave_sink(1:3, ks)
                end if
             end if
             ip = nextp(ip)
          end do
       end do
    end do
  end subroutine apply_wave_kick_to_sinks

  subroutine mesh_drift_dispatch(M, hbar, dtau, terms_used, remesh_loss_io)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: hbar, dtau
    integer, intent(out) :: terms_used
    real(dp), intent(inout), optional :: remesh_loss_io
    integer :: low_f, n_sub, s_i, t_sub
    real(dp) :: sub_dt, mass_now
    real(dp), allocatable :: za_re(:,:,:,:), za_im(:,:,:,:), zb_re(:,:,:,:), zb_im(:,:,:,:), gain_low(:,:,:,:)

    M%last_dtau = dtau
    terms_used = 0
    if (hbar <= 0.0d0 .or. dtau == 0.0d0) return
    if (M%first_wave <= M%base) then
       call mesh_drift(M, hbar, dtau, terms_used)
       return
    end if
    low_f = M%first_wave - 1
    n_sub = fluid_substeps(M, hbar, dtau)
    sub_dt = dtau / dble(n_sub)
    M%fluid_added = 0.0d0
    do s_i = 1, n_sub
       if (M%top >= M%first_wave) then
          allocate(za_re(LO:HI, LO:HI, LO:HI, max(M%lev(low_f)%nb, 1)))
          allocate(za_im(LO:HI, LO:HI, LO:HI, max(M%lev(low_f)%nb, 1)))
          allocate(zb_re(LO:HI, LO:HI, LO:HI, max(M%lev(low_f)%nb, 1)))
          allocate(zb_im(LO:HI, LO:HI, LO:HI, max(M%lev(low_f)%nb, 1)))
          call fluid_wave(M, hbar, za_re, za_im)
          zb_re = za_re
          zb_im = za_im
          call fluid_covered(M, za_re, za_im)
          call mesh_drift_crossing(M, hbar, sub_dt, zb_re, zb_im, gain_low, t_sub)
          terms_used = max(terms_used, t_sub)
          call fluid_covered(M, zb_re, zb_im)
          call fluid_step(M, hbar, sub_dt, .true., za_re, za_im, zb_re, zb_im, .true., gain_low)
          deallocate(za_re, za_im, zb_re, zb_im, gain_low)
       else
          call fluid_step(M, hbar, sub_dt, .false., have_gain=.false.)
       end if
    end do
    if (M%fluid_added > 0.0d0) then
       mass_now = mesh_mass(M)
       if (mass_now > M%fluid_added) then
          if (present(remesh_loss_io)) remesh_loss_io = max(remesh_loss_io, M%fluid_added / mass_now)
          call scale_all_field(M, sqrt((mass_now - M%fluid_added) / mass_now))
       end if
    end if
  end subroutine mesh_drift_dispatch

  logical function fdm_skip_ramses_poisson() result(skip_p)
    use amr_commons, only: use_fdm, fdm_kinetic, fdm_use_hjm, hydro, sink
    use amr_parameters, only: fdm_composite_gravity, fdm_direct_sink_gravity
    skip_p = .false.
    if (.not. use_fdm) return
    if (fdm_kinetic /= 2 .or. fdm_use_hjm .or. (.not. fdm_composite_gravity) .or. hydro) return
    if (sink .and. (.not. fdm_direct_sink_gravity)) return
    skip_p = .not. ramses_has_non_sink_particles()
  end function fdm_skip_ramses_poisson

  logical function fdm_skip_ramses_sink_clouds() result(skip_c)
    use amr_commons, only: sink
    use amr_parameters, only: fdm_direct_sink_gravity, bondi, sink_AGN
    use pm_parameters, only: create_sinks
    skip_c = fdm_skip_ramses_poisson() .and. sink .and. fdm_direct_sink_gravity &
         .and. (.not. create_sinks) .and. (.not. bondi) .and. (.not. sink_AGN)
  end function fdm_skip_ramses_sink_clouds

  subroutine fdm_fine_drift(dtau)
    use fdm_commons, only: hbar_code, fdm_last_cheb_terms, fdm_remesh_loss
    real(dp), intent(in) :: dtau
    g_step_valid = .false.
    call zoom_drift(g_mesh, dtau)
    call mesh_drift_dispatch(g_mesh, hbar_code, dtau, fdm_last_cheb_terms, fdm_remesh_loss)
  end subroutine fdm_fine_drift

  subroutine solve_all_levels_poisson()
    use amr_commons, only: levelmin, nlevelmax, numbtot
    use poisson_parameters, only: cg_levelmin
    integer :: lv
    do lv = levelmin, nlevelmax
       if (numbtot(1, lv) == 0) exit
       call rho_fine(lv, 1)
    end do
    do lv = levelmin, nlevelmax
       if (numbtot(1, lv) == 0) exit
       if (lv > levelmin) then
          if (lv >= cg_levelmin) then
             call phi_fine_cg(lv, 1)
          else
             call multigrid_fine(lv, 1)
          end if
       else
          call multigrid_fine(levelmin, 1)
       end if
    end do
  end subroutine solve_all_levels_poisson

  subroutine fdm_fine_close_step()
    use amr_commons, only: nstep_coarse, fdm_sink_ledger, fdm_sink_ledger_interval, cosmo, aexp, t
    use amr_parameters, only: fdm_bh_ramp_time
    use fdm_commons, only: fdm_pending_dt, fdm_pending_dt_sink, fdm_fine_topology_ver
    real(dp), allocatable :: g_ws(:,:), g_wo(:,:)
    real(dp) :: dt_closed, s_close, ds_ramp
    logical :: have_ws
    if (fdm_pending_dt == 0.0d0 .and. fdm_pending_dt_sink == 0.0d0) return
    dt_closed = max(fdm_pending_dt, fdm_pending_dt_sink)
    s_close = merge(1.0d0, bh_ramp_factor(t, fdm_bh_ramp_time), cosmo)
    call fdm_fine_compute_forces(g_ws, have_ws, g_wo, s_ramp_in=s_close)
    if (.not. cosmo .and. fdm_bh_ramp_time > 0.0d0) then
       ds_ramp = s_close - g_step_s_open
       if (ds_ramp /= 0.0d0) g_w_ramp = g_w_ramp + 0.5d0 * ds_ramp * g_v_bhw
    end if
    if (fdm_pending_dt /= 0.0d0) then
       call fdm_fine_kick(0.5d0 * fdm_pending_dt)
       call fdm_fine_sync_to_ramses(.true.)
       fdm_pending_dt = 0.0d0
    end if
    if (fdm_pending_dt_sink /= 0.0d0) then
       if (have_ws) call apply_wave_kick_to_sinks(0.5d0 * fdm_pending_dt_sink, g_ws)
       fdm_pending_dt_sink = 0.0d0
    end if
    if (fdm_sink_ledger .and. mod(nstep_coarse, max(1, fdm_sink_ledger_interval)) == 0) then
       if (allocated(g_wo)) then
          call fdm_write_sink_ledger_row(dt_closed, g_wo, size(g_wo, 2))
       else
          call fdm_write_sink_ledger_row(dt_closed)
       end if
    end if
    ! Cache forces for the immediately following fdm_fine_open_step (kick preserves |psi|^2 and xsink)
    if (allocated(g_step_ws)) deallocate(g_step_ws)
    if (allocated(g_step_wo)) deallocate(g_step_wo)
    if (allocated(g_ws)) call move_alloc(g_ws, g_step_ws)
    if (allocated(g_wo)) call move_alloc(g_wo, g_step_wo)
    g_step_have_ws = have_ws
    g_step_topover = fdm_fine_topology_ver
    g_step_aexp = aexp
    g_step_s_open = s_close
    g_step_valid = .true.
  end subroutine fdm_fine_close_step

  subroutine fdm_fine_sync_and_close_output()
    use amr_commons, only: hydro, cosmo, t
    use amr_parameters, only: fdm_composite_gravity, fdm_bh_ramp_time
    use fdm_commons, only: fdm_pending_dt
    real(dp), allocatable :: g_ws(:,:)
    real(dp) :: s_out
    logical :: have_ws
    ! Close psi for snapshot output ONLY; leave vsink and fdm_pending_dt_sink intact
    ! so the subsequent fdm_fine_close_step (or post-restart close) completes sink KDK once.
    g_step_valid = .false.
    if (fdm_pending_dt == 0.0d0) return
    if (.not. (fdm_composite_gravity .and. .not. hydro .and. .not. ramses_has_non_sink_particles())) then
       call solve_all_levels_poisson()
    end if
    s_out = merge(1.0d0, bh_ramp_factor(t, fdm_bh_ramp_time), cosmo)
    call fdm_fine_compute_forces(g_ws, have_ws, s_ramp_in=s_out)
    call fdm_fine_kick(0.5d0 * fdm_pending_dt)
    call fdm_fine_sync_to_ramses(.true.)
    fdm_pending_dt = 0.0d0
    if (allocated(g_ws)) deallocate(g_ws)
  end subroutine fdm_fine_sync_and_close_output

  subroutine fdm_fine_open_step(dtau)
    use amr_commons, only: hydro, nstep_coarse, nrestart, t, fdm_sink_ledger, cosmo, aexp
    use amr_parameters, only: fdm_split_order, fdm_composite_gravity, fdm_bh_ramp_time
    use fdm_commons, only: fdm_pending_dt, fdm_pending_dt_sink, fdm_fine_topology_ver
    real(dp), intent(in) :: dtau
    real(dp) :: yw1, yw0, scale_a, s_open, s_next, ds_ramp
    real(dp), allocatable :: g_ws(:,:), g_wo(:,:)
    integer :: lv_sc
    logical :: have_ws

    if (dtau == 0.0d0) return
    s_open = merge(1.0d0, bh_ramp_factor(t - dtau, fdm_bh_ramp_time), cosmo)
    s_next = merge(1.0d0, bh_ramp_factor(t, fdm_bh_ramp_time), cosmo)
    if (g_step_valid .and. g_step_topover == fdm_fine_topology_ver .and. g_mesh%initialized &
         .and. abs(g_step_s_open - s_open) <= 1.0d-14) then
       have_ws = g_step_have_ws
       if (allocated(g_step_ws)) call move_alloc(g_step_ws, g_ws)
       if (allocated(g_step_wo)) call move_alloc(g_step_wo, g_wo)
       g_step_valid = .false.
       if (cosmo .and. g_step_aexp > 0.0d0 .and. aexp /= g_step_aexp) then
          scale_a = aexp / g_step_aexp
          do lv_sc = g_mesh%base, g_mesh%top
             g_mesh%lev(lv_sc)%phi = scale_a * g_mesh%lev(lv_sc)%phi
          end do
          if (allocated(g_ws)) g_ws = scale_a * g_ws
          if (allocated(g_wo)) g_wo = scale_a * g_wo
       end if
    else
       g_step_valid = .false.
       call fdm_fine_rebuild_from_ramses()
       call fdm_fine_compute_forces(g_ws, have_ws, g_wo, s_ramp_in=s_open)
    end if
    if (fdm_sink_ledger .and. nstep_coarse == 0 .and. nrestart == 0 .and. .not. g_ledger_step0_done) then
       g_w_ramp = 0.0d0
       if (allocated(g_wo)) then
          call fdm_write_sink_ledger_row(0.0d0, g_wo, size(g_wo, 2), t - dtau)
       else
          call fdm_write_sink_ledger_row(0.0d0, t_override=t - dtau)
       end if
       g_ledger_step0_done = .true.
    end if
    g_step_s_open = s_open
    if (.not. cosmo .and. fdm_bh_ramp_time > 0.0d0) then
       ds_ramp = s_next - s_open
       if (ds_ramp /= 0.0d0) g_w_ramp = g_w_ramp + 0.5d0 * ds_ramp * g_v_bhw
    end if

    if (fdm_split_order == 4) then
       yw1 = 1.0d0 / (2.0d0 - 2.0d0**(1.0d0/3.0d0))
       yw0 = 1.0d0 - 2.0d0 * yw1
       ! Stage 1: s1
       call fdm_fine_kick(0.5d0 * yw1 * dtau)
       call fdm_fine_drift(yw1 * dtau)
       call fdm_fine_sync_to_ramses(.true.)
       if (.not. (fdm_composite_gravity .and. .not. hydro .and. .not. ramses_has_non_sink_particles())) &
            call solve_all_levels_poisson()
       call fdm_fine_compute_forces()
       call fdm_fine_kick(0.5d0 * (yw1 + yw0) * dtau)
       ! Stage 2: s0 (negative)
       call fdm_fine_drift(yw0 * dtau)
       call fdm_fine_sync_to_ramses(.true.)
       if (.not. (fdm_composite_gravity .and. .not. hydro .and. .not. ramses_has_non_sink_particles())) &
            call solve_all_levels_poisson()
       call fdm_fine_compute_forces()
       call fdm_fine_kick(0.5d0 * (yw0 + yw1) * dtau)
       ! Stage 3: s1
       call fdm_fine_drift(yw1 * dtau)
       call fdm_fine_sync_to_ramses(.true.)
       if (.not. (fdm_composite_gravity .and. .not. hydro .and. .not. ramses_has_non_sink_particles())) &
            call solve_all_levels_poisson()
       call fdm_fine_compute_forces()
       call fdm_fine_kick(0.5d0 * yw1 * dtau)
       call fdm_fine_sync_to_ramses(.true.)
       fdm_pending_dt = 0.0d0
       fdm_pending_dt_sink = 0.0d0
    else
       ! Strang DKD split across step boundary: open K(dt/2) D(dt), close K(dt/2) on new Phi
       call fdm_fine_kick(0.5d0 * dtau)
       if (have_ws) then
          call apply_wave_kick_to_sinks(0.5d0 * dtau, g_ws)
          if (fdm_skip_ramses_sink_clouds()) call drift_direct_sinks(dtau)
          fdm_pending_dt_sink = dtau
       else
          fdm_pending_dt_sink = 0.0d0
       end if
       call fdm_fine_drift(dtau)
       call fdm_fine_sync_to_ramses(.true.)
       fdm_pending_dt = dtau
    end if
    if (allocated(g_ws)) deallocate(g_ws)
    if (allocated(g_wo)) deallocate(g_wo)
  end subroutine fdm_fine_open_step

  ! ================================================================
  ! Refinement flagging & 4^3-octant / 27-neighbor proper-nesting closure
  ! ================================================================
  subroutine fdm_fine_flag_level(ilevel)
    use amr_commons, only: active, son, flag1, xg, nlevelmax, levelmin, &
         icoarse_min, jcoarse_min, kcoarse_min, icoarse_max, hydro, omega_m, omega_b, ncoarse, &
         cosmo, aexp, sink, myid
    use amr_parameters, only: fdm_nrefine_dB, fdm_refine_rho_min, fdm_refine_overdens, fdm_refine_stay, fdm_hole_cells, &
         fdm_fluid_rho, fdm_fluid_bend, fdm_fluid_steps, fdm_center_refine_r
    use fdm_commons, only: fdm_fast_share, hbar_code, fdm_norm_init
    use pm_commons, only: nsink, xsink, msink
#include "amr_index.h"
    integer, intent(in) :: ilevel
    type(level_pad_t) :: xre(MAX_LEV), xim(MAX_LEV)
    type(level_cell_t) :: rho_c(MAX_LEV), k2_c(MAX_LEV), fl_want(MAX_LEV), rmax_c(MAX_LEV)
    real(dp), allocatable :: z_re(:,:,:,:), z_im(:,:,:,:), known_fl(:,:,:,:)
    integer :: lv, low_op, b, i, j, k, o, q, ci, cj, ck, n_oct, n_hit
    integer :: n_side, g(3), b_xyz(3), sub_xyz(3), oct_xyz(3), igrid, ind, icell, idx_b
    integer :: ks, side_o, lo_o(3), cnt_o(3), q_o, ox_h, oy_h, oz_h, ob_bit
    real(dp) :: lim_k2, ease, gsum, msum, dm_share, scale_lvl, skip_loc(3), s_g
    real(dp) :: factG, b_rad, size_o, x_m(3), fast_fl, mean_fl, rmax_oct, rho_min_eff
    logical :: is_fine, beyond, has_fl, has_w, ok_rho, ok_od
    integer(int64), allocatable :: want_k(:), want_tmp(:), want_all(:)
    integer :: n_want, n_all, cap_want
    integer(int64) :: bk, ok_key

    if (ilevel < g_mesh%base .or. ilevel >= nlevelmax) return
    if (.not. g_mesh%initialized) call fdm_fine_init_from_ramses()
    if (ilevel > g_mesh%top) return

    dm_share = 1.0d0
    if (hydro .and. omega_m > 0.0d0) dm_share = 1.0d0 - omega_b / omega_m
    has_fl = (g_mesh%first_wave > g_mesh%base)
    has_w = (g_mesh%top >= g_mesh%first_wave)
    low_op = merge(max(g_mesh%base, g_mesh%first_wave - 1), g_mesh%base, has_fl)

    call alloc_level_pad(g_mesh, xre)
    call alloc_level_pad(g_mesh, xim)
    call alloc_level_cell(g_mesh, rho_c)
    call alloc_level_cell(g_mesh, k2_c)
    call alloc_level_cell(g_mesh, rmax_c)
    if (has_fl .and. has_w) then
       allocate(z_re(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_op)%nb, 1)))
       allocate(z_im(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_op)%nb, 1)))
       allocate(known_fl(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_op)%nb, 1)))
       call fluid_wave(g_mesh, hbar_code, z_re, z_im)
       call fluid_covered(g_mesh, z_re, z_im)
       call fluid_extend(g_mesh, hbar_code, z_re, z_im, known_fl)
       fast_fl = fluid_too_fast(g_mesh, hbar_code, z_re, z_im)
       if (fast_fl > 0.01d0) then
          if (myid == 1) write(*,'(A,F6.2,A,I0)') 'ERROR: ', 100.0d0 * fast_fl, &
               '% of fluid beside wave exceeds 2*pi/3 rad/cell; increase fdm_fluid_levels > ', &
               g_mesh%first_wave - g_mesh%base
          call clean_stop
       end if
       xre(low_op)%a = z_re
       xim(low_op)%a = z_im
    end if
    do lv = g_mesh%first_wave, g_mesh%top
       do b = 1, g_mesh%lev(lv)%nb
          xre(lv)%a(0:NB-1,0:NB-1,0:NB-1,b) = g_mesh%lev(lv)%psi_re(0:NB-1,0:NB-1,0:NB-1,b)
          xim(lv)%a(0:NB-1,0:NB-1,0:NB-1,b) = g_mesh%lev(lv)%psi_im(0:NB-1,0:NB-1,0:NB-1,b)
       end do
    end do
    if (has_w) then
       call fill_around_range(g_mesh, low_op, xre)
       call fill_around_range(g_mesh, low_op, xim)
    end if

    do lv = g_mesh%first_wave, g_mesh%top
       associate(L => g_mesh%lev(lv))
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                     rho_c(lv)%a(i,j,k,b) = xre(lv)%a(i,j,k,b)**2 + xim(lv)%a(i,j,k,b)**2
                     rmax_c(lv)%a(i,j,k,b) = rho_c(lv)%a(i,j,k,b)
                     s_g = 0.0d0
                     beyond = (i == 0 .and. open_side_d(L, b, 13, 0, 0))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i-1,j,k,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i-1,j,k,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     beyond = (i == NB-1 .and. open_side_d(L, b, 13, 0, 1))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i+1,j,k,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i+1,j,k,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     beyond = (j == 0 .and. open_side_d(L, b, 13, 1, 0))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i,j-1,k,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i,j-1,k,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     beyond = (j == NB-1 .and. open_side_d(L, b, 13, 1, 1))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i,j+1,k,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i,j+1,k,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     beyond = (k == 0 .and. open_side_d(L, b, 13, 2, 0))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i,j,k-1,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i,j,k-1,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     beyond = (k == NB-1 .and. open_side_d(L, b, 13, 2, 1))
                     s_g = s_g + 0.5d0*((xre(lv)%a(i,j,k+1,b)-xre(lv)%a(i,j,k,b))**2 + &
                          (xim(lv)%a(i,j,k+1,b)-xim(lv)%a(i,j,k,b))**2) * merge(1.0d0/2.25d0, 1.0d0, beyond)
                     k2_c(lv)%a(i,j,k,b) = s_g / (L%h * L%h)
                  end do
               end do
            end do
         end do
       end associate
    end do
    do lv = g_mesh%top, max(g_mesh%first_wave, ilevel) + 1, -1
       call cm_restrict_mean_cell(g_mesh, lv, k2_c(lv)%a, k2_c(lv - 1)%a)
       call cm_restrict_mean_cell(g_mesh, lv, rho_c(lv)%a, rho_c(lv - 1)%a)
       call cm_restrict_max_cell(g_mesh, lv, rmax_c(lv)%a, rmax_c(lv - 1)%a)
    end do

    lim_k2 = (TWOPI_DP / dble(max(fdm_nrefine_dB, 1)))**2
    associate(L => g_mesh%lev(ilevel))
      cap_want = max(L%nb * 8, 16)
      allocate(want_k(cap_want))
      n_want = 0
      if (ilevel < g_mesh%first_wave) then
         call alloc_level_cell_range(g_mesh, g_mesh%base, min(g_mesh%top, g_mesh%first_wave - 1), fl_want)
         mean_fl = merge(fdm_norm_init, g_mesh%mean_mass, fdm_norm_init > 0.0d0)
         if (mean_fl <= 0.0d0) mean_fl = mesh_mass(g_mesh) / (g_mesh%boxlen_eff**3)
         if (has_w) then
            call fluid_mark_octants(g_mesh, hbar_code, g_mesh%last_dtau, fdm_fluid_rho * mean_fl, &
                 fdm_fluid_bend, fdm_fluid_steps, nlevelmax, .true., z_re, z_im, known_fl, fl_want)
         else
            call fluid_mark_octants(g_mesh, hbar_code, g_mesh%last_dtau, fdm_fluid_rho * mean_fl, &
                 fdm_fluid_bend, fdm_fluid_steps, nlevelmax, .false., want_arr=fl_want)
         end if
         do b = 1, L%nb
            do o = 0, 7
               if (fl_want(ilevel)%a(iand(o,1), iand(ishft(o,-1),1), ishft(o,-2), b) > 0.5d0) then
                  if (n_want >= cap_want) then
                     allocate(want_tmp(2 * cap_want))
                     want_tmp(1:n_want) = want_k(1:n_want)
                     call move_alloc(want_tmp, want_k)
                     cap_want = 2 * cap_want
                  end if
                  n_want = n_want + 1
                  want_k(n_want) = ior(ishft(L%key(b), 3), int(o, int64))
               end if
            end do
         end do
         call free_level_cell_range(g_mesh%base, min(g_mesh%top, g_mesh%first_wave - 1), fl_want)
      else
         do b = 1, L%nb
            do o = 0, 7
               if (ilevel == g_mesh%first_wave .and. ilevel > g_mesh%base) then
                  if (beside_border(L, b, o)) cycle
               end if
               is_fine = btest(L%cv(b), cm_oct_bit(iand(o,1), iand(ishft(o,-1),1), ishft(o,-2)))
               gsum = 0.0d0; msum = 0.0d0; rmax_oct = 0.0d0
               do q = 0, 63
                  ci = 4*iand(o,1) + iand(q,3)
                  cj = 4*iand(ishft(o,-1),1) + iand(ishft(q,-2),3)
                  ck = 4*ishft(o,-2) + ishft(q,-4)
                  gsum = gsum + k2_c(ilevel)%a(ci,cj,ck,b)
                  msum = msum + rho_c(ilevel)%a(ci,cj,ck,b)
                  rmax_oct = max(rmax_oct, rmax_c(ilevel)%a(ci,cj,ck,b))
               end do
            ease = merge(fdm_refine_stay, 1.0d0, is_fine)
            ok_od = .false.
            if (cosmo .and. fdm_refine_overdens > 0.0d0) then
               ok_od = (rmax_oct * ease > fdm_refine_overdens * dm_share * (0.25d0 ** max(0, nlevelmax - 1 - ilevel)))
            end if
            if (gsum * L%h * L%h * ease * ease > lim_k2 * msum .or. ok_od) then
               block
                 integer :: b_xyz_z(3)
                 if (g_mesh%n_zoom > 0) then
                    call cm_key_xyz(L%key(b), b_xyz_z)
                    if (zoom_rule_fn(g_mesh, ilevel, b_xyz_z, o) < 0) cycle
                 end if
               end block
               if (ok_od) then
                  ok_rho = .true.
               else if (cosmo .and. fdm_refine_rho_min > 0.0d0) then
                  rho_min_eff = fdm_refine_rho_min * dm_share * (0.25d0 ** max(0, nlevelmax - 1 - ilevel))
                  ok_rho = (rmax_oct * ease > rho_min_eff)
               else
                  ok_rho = ((msum / 64.0d0) * ease > fdm_refine_rho_min * dm_share)
               end if
               if (ok_rho) then
                  if (n_want >= cap_want) then
                     allocate(want_tmp(2 * cap_want))
                     want_tmp(1:n_want) = want_k(1:n_want)
                     call move_alloc(want_tmp, want_k)
                     cap_want = 2 * cap_want
                  end if
                  n_want = n_want + 1
                  want_k(n_want) = ior(ishft(L%key(b), 3), int(o, int64))
               end if
            end if
            end do
         end do
      end if
      ! Bohr-radius refinement around SMBHs (fdm_hole_cells, CosmoLag around_holes)
      if (fdm_hole_cells > 0.0d0 .and. ilevel < nlevelmax .and. sink .and. nsink > 0) then
         if (cosmo) then
            factG = (3.0d0 / (8.0d0 * PI_DP)) * omega_m * aexp
         else
            factG = 1.0d0
         end if
         size_o = 4.0d0 * L%h
         side_o = L%n / 4
         skip_loc = [dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)] * g_mesh%boxlen_eff
         do ks = 1, nsink
            b_rad = hbar_code * hbar_code / max(factG * msink(ks), 1.0d-300)
            if (b_rad >= fdm_hole_cells * L%h) cycle
            do i = 1, 3
               x_m(i) = modulo(xsink(ks, i) - skip_loc(i), g_mesh%boxlen_eff)
               lo_o(i) = floor((x_m(i) - fdm_hole_cells * L%h) / size_o)
               cnt_o(i) = floor((x_m(i) + fdm_hole_cells * L%h) / size_o) - lo_o(i) + 1
               if (cnt_o(i) > side_o) cnt_o(i) = side_o
            end do
            do q_o = 0, cnt_o(1) * cnt_o(2) * cnt_o(3) - 1
               ox_h = modulo(lo_o(1) + modulo(q_o, cnt_o(1)), side_o)
               oy_h = modulo(lo_o(2) + modulo(q_o / cnt_o(1), cnt_o(2)), side_o)
               oz_h = modulo(lo_o(3) + q_o / (cnt_o(1) * cnt_o(2)), side_o)
               b_xyz = [ox_h / 2, oy_h / 2, oz_h / 2]
               ob_bit = iand(ox_h, 1) + 2*iand(oy_h, 1) + 4*iand(oz_h, 1)
               if (g_mesh%n_zoom > 0) then
                  if (zoom_rule_fn(g_mesh, ilevel, b_xyz, ob_bit) < 0) cycle
               end if
               if (n_want >= cap_want) then
                  allocate(want_tmp(2 * cap_want))
                  want_tmp(1:n_want) = want_k(1:n_want)
                  call move_alloc(want_tmp, want_k)
                  cap_want = 2 * cap_want
               end if
               n_want = n_want + 1
               want_k(n_want) = ior(ishft(cm_key(b_xyz(1), b_xyz(2), b_xyz(3)), 3), int(ob_bit, int64))
            end do
         end do
      end if
      ! Enforce deterministic nested nuclear refinement boxes around binary COM (or box center)
      if (fdm_center_refine_r(ilevel) > 0.0d0 .and. ilevel < nlevelmax) then
         block
           real(dp) :: x_ctr(3), m_sum, dx_s(3), r_box
           r_box = fdm_center_refine_r(ilevel)
           size_o = 4.0d0 * L%h
           side_o = L%n / 4
           skip_loc = [dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)] * g_mesh%boxlen_eff
           if (sink .and. nsink > 0) then
              x_ctr = xsink(1, 1:3) - skip_loc
              m_sum = msink(1)
              dx_s = 0.0d0
              do ks = 2, nsink
                 do i = 1, 3
                    dx_s(i) = dx_s(i) + msink(ks) * (xsink(ks, i) - xsink(1, i) - &
                         g_mesh%boxlen_eff * dnint((xsink(ks, i) - xsink(1, i)) / g_mesh%boxlen_eff))
                 end do
                 m_sum = m_sum + msink(ks)
              end do
              do i = 1, 3
                 x_ctr(i) = modulo(x_ctr(i) + dx_s(i) / max(m_sum, 1.0d-300), g_mesh%boxlen_eff)
              end do
           else
              x_ctr = 0.5d0 * g_mesh%boxlen_eff
           end if
           do i = 1, 3
              lo_o(i) = floor((x_ctr(i) - r_box) / size_o)
              cnt_o(i) = floor((x_ctr(i) + r_box) / size_o) - lo_o(i) + 1
              if (cnt_o(i) > side_o) cnt_o(i) = side_o
           end do
           do q_o = 0, cnt_o(1) * cnt_o(2) * cnt_o(3) - 1
              ox_h = modulo(lo_o(1) + modulo(q_o, cnt_o(1)), side_o)
              oy_h = modulo(lo_o(2) + modulo(q_o / cnt_o(1), cnt_o(2)), side_o)
              oz_h = modulo(lo_o(3) + q_o / (cnt_o(1) * cnt_o(2)), side_o)
              b_xyz = [ox_h / 2, oy_h / 2, oz_h / 2]
              ob_bit = iand(ox_h, 1) + 2*iand(oy_h, 1) + 4*iand(oz_h, 1)
              if (g_mesh%n_zoom > 0) then
                 if (zoom_rule_fn(g_mesh, ilevel, b_xyz, ob_bit) < 0) cycle
              end if
              if (n_want >= cap_want) then
                 allocate(want_tmp(2 * cap_want))
                 want_tmp(1:n_want) = want_k(1:n_want)
                 call move_alloc(want_tmp, want_k)
                 cap_want = 2 * cap_want
              end if
              n_want = n_want + 1
              want_k(n_want) = ior(ishft(cm_key(b_xyz(1), b_xyz(2), b_xyz(3)), 3), int(ob_bit, int64))
           end do
         end block
      end if
      ! Enforce zoom region rules on ilevel (CosmoLag wanted_octants)
      if (g_mesh%n_zoom > 0) then
         block
           integer :: n_keep, iz_k, b_xyz_z(3), o_z, zr
           integer(int64) :: ok_z
           n_keep = 0
           do iz_k = 1, n_want
              ok_z = want_k(iz_k)
              call cm_key_xyz(ishft(ok_z, -3), b_xyz_z)
              o_z = iand(int(ok_z), 7)
              if (zoom_rule_fn(g_mesh, ilevel, b_xyz_z, o_z) >= 0) then
                 n_keep = n_keep + 1
                 want_k(n_keep) = ok_z
              end if
           end do
           n_want = n_keep
           do b = 1, L%nb
              call cm_key_xyz(L%key(b), b_xyz_z)
              do o_z = 0, 7
                 zr = zoom_rule_fn(g_mesh, ilevel, b_xyz_z, o_z)
                 if (zr > 0) then
                    if (ilevel == g_mesh%first_wave .and. ilevel > g_mesh%base) then
                       if (beside_border(L, b, o_z)) cycle
                    end if
                    if (n_want >= cap_want) then
                       allocate(want_tmp(2 * cap_want))
                       want_tmp(1:n_want) = want_k(1:n_want)
                       call move_alloc(want_tmp, want_k)
                       cap_want = 2 * cap_want
                    end if
                    n_want = n_want + 1
                    want_k(n_want) = ior(ishft(L%key(b), 3), int(o_z, int64))
                 end if
              end do
           end do
         end block
      end if
    end associate

    call gather_global_unique_keys(g_mesh, want_k, n_want, want_all, n_all)
    deallocate(want_k)

    ! Mark all 64 cells of every flagged 4^3 octant on RAMSES active(ilevel)
    if (n_all > 0) then
       skip_loc = [dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)]
       scale_lvl = 2.0d0**(ilevel - 1)
       do i = 1, active(ilevel)%ngrid
          igrid = active(ilevel)%igrid(i)
          g(1) = nint((xg(igrid, 1) - skip_loc(1)) * scale_lvl - 0.5d0)
          g(2) = nint((xg(igrid, 2) - skip_loc(2)) * scale_lvl - 0.5d0)
          g(3) = nint((xg(igrid, 3) - skip_loc(3)) * scale_lvl - 0.5d0)
          b_xyz = g / 4
          sub_xyz = modulo(g, 4)
          oct_xyz = sub_xyz / 2
          bk = cm_key(b_xyz(1), b_xyz(2), b_xyz(3))
          ok_key = ior(ishft(bk, 3), int(oct_xyz(1) + 2*oct_xyz(2) + 4*oct_xyz(3), int64))
          if (find_key(want_all, n_all, ok_key) > 0) then
             do ind = 1, twotondim
                flag1(ICELL_OF(igrid, ind)) = 1
             end do
          end if
       end do
    end if
    deallocate(want_all)
    if (allocated(z_re)) deallocate(z_re, z_im, known_fl)
    call free_level_pad(g_mesh, xre)
    call free_level_pad(g_mesh, xim)
    call free_level_cell(g_mesh, rho_c)
    call free_level_cell(g_mesh, k2_c)
    call free_level_cell(g_mesh, rmax_c)
  end subroutine fdm_fine_flag_level

  subroutine fdm_fine_clear_pending_flags()
    integer :: lv
    do lv = 1, MAX_LEV
       if (allocated(g_pending_oct(lv)%k)) deallocate(g_pending_oct(lv)%k)
       g_pending_oct(lv)%n = 0
       g_has_pending_oct(lv) = .false.
    end do
  end subroutine fdm_fine_clear_pending_flags

  subroutine fdm_fine_close_level_flags(ilevel)
    use amr_commons, only: active, son, flag1, xg, nlevelmax, levelmin, &
         icoarse_min, jcoarse_min, kcoarse_min, numbtot, ncoarse, init, nflag
#include "amr_index.h"
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer, intent(in) :: ilevel
    integer :: i, ind, igrid, n_loc, n_glob, n_halo, n_child_keep, side_oct, d, ox(3), nx_o(3), info
    logical :: any_flag
    real(dp) :: skip_loc(3), scale_lvl
    integer :: g(3), b_xyz(3), oct_xyz(3)
    integer(int64) :: bk, ok_key
    integer(int64), allocatable :: loc_k(:), glob_k(:)

    if (ilevel < levelmin .or. ilevel >= nlevelmax) return
#ifndef WITHOUTMPI
    g_mesh%comm = MPI_COMM_WORLD
    call MPI_COMM_RANK(MPI_COMM_WORLD, g_mesh%me, info)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, g_mesh%nrank, info)
#else
    g_mesh%comm = 0; g_mesh%me = 0; g_mesh%nrank = 1
#endif
    skip_loc = [dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)]
    scale_lvl = 2.0d0**(ilevel - 1)
    side_oct = 2**(ilevel - 2)   ! 4^3 octants per box side at level ilevel

    n_halo = 0
    if (ilevel + 1 < nlevelmax .and. g_has_pending_oct(ilevel + 1)) then
       if (numbtot(1, ilevel + 1) > 0) then
          n_halo = g_pending_oct(ilevel + 1)%n * 27
       else
          if (allocated(g_pending_oct(ilevel + 1)%k)) deallocate(g_pending_oct(ilevel + 1)%k)
          g_pending_oct(ilevel + 1)%n = 0
          g_has_pending_oct(ilevel + 1) = .false.
       end if
    end if
    n_child_keep = 0
    if (ilevel + 1 < nlevelmax) n_child_keep = active(ilevel + 1)%ngrid
    allocate(loc_k(max(active(ilevel)%ngrid + n_child_keep + n_halo, 1)))
    n_loc = 0

    ! Any flagged cell in a 4^3 octant promotes the entire octant
    do i = 1, active(ilevel)%ngrid
       igrid = active(ilevel)%igrid(i)
       any_flag = .false.
       do ind = 1, twotondim
          if (flag1(ICELL_OF(igrid, ind)) /= 0) then
             any_flag = .true.
             exit
          end if
       end do
       if (.not. any_flag) cycle
       g(1) = nint((xg(igrid, 1) - skip_loc(1)) * scale_lvl - 0.5d0)
       g(2) = nint((xg(igrid, 2) - skip_loc(2)) * scale_lvl - 0.5d0)
       g(3) = nint((xg(igrid, 3) - skip_loc(3)) * scale_lvl - 0.5d0)
       b_xyz = g / 4
       oct_xyz = modulo(g, 4) / 2
       if (.not. init .and. g_mesh%n_zoom > 0 .and. g_mesh%initialized) then
          if (zoom_rule_fn(g_mesh, ilevel, b_xyz, oct_xyz(1) + 2*oct_xyz(2) + 4*oct_xyz(3)) < 0) cycle
       end if
       bk = cm_key(b_xyz(1), b_xyz(2), b_xyz(3))
       n_loc = n_loc + 1
       loc_k(n_loc) = ior(ishft(bk, 3), int(oct_xyz(1) + 2*oct_xyz(2) + 4*oct_xyz(3), int64))
    end do

    ! Protect parent 4^3 octants of any child grid at ilevel+1 that still has grandchildren (son>0) or flags
    if (ilevel + 1 < nlevelmax) then
       do i = 1, active(ilevel + 1)%ngrid
          igrid = active(ilevel + 1)%igrid(i)
          any_flag = .false.
          do ind = 1, twotondim
             if (son(ICELL_OF(igrid, ind)) > 0 .or. flag1(ICELL_OF(igrid, ind)) /= 0) then
                any_flag = .true.
                exit
             end if
          end do
          if (.not. any_flag) cycle
          g(1) = modulo(floor((xg(igrid, 1) - skip_loc(1)) * scale_lvl), 2 * side_oct)
          g(2) = modulo(floor((xg(igrid, 2) - skip_loc(2)) * scale_lvl), 2 * side_oct)
          g(3) = modulo(floor((xg(igrid, 3) - skip_loc(3)) * scale_lvl), 2 * side_oct)
          b_xyz = g / 4
          oct_xyz = modulo(g, 4) / 2
          bk = cm_key(b_xyz(1), b_xyz(2), b_xyz(3))
          n_loc = n_loc + 1
          loc_k(n_loc) = ior(ishft(bk, 3), int(oct_xyz(1) + 2*oct_xyz(2) + 4*oct_xyz(3), int64))
       end do
    end if

    ! Add 27-neighbor closure of child level's wanted 4^3 octants
    if (n_halo > 0) then
       do i = 1, g_pending_oct(ilevel + 1)%n
          ok_key = g_pending_oct(ilevel + 1)%k(i)
          call cm_key_xyz(ishft(ok_key, -3), b_xyz)
          oct_xyz(1) = iand(int(ok_key), 1)
          oct_xyz(2) = iand(ishft(int(ok_key), -1), 1)
          oct_xyz(3) = iand(ishft(int(ok_key), -2), 1)
          ox = 2*b_xyz + oct_xyz   ! in 0 .. 2*side_oct - 1
          do d = 0, 26
             nx_o(1) = modulo(ox(1) + modulo(d,3) - 1 + 2*side_oct, 2*side_oct) / 2
             nx_o(2) = modulo(ox(2) + modulo(d/3,3) - 1 + 2*side_oct, 2*side_oct) / 2
             nx_o(3) = modulo(ox(3) + d/9 - 1 + 2*side_oct, 2*side_oct) / 2
             b_xyz = nx_o / 2
             oct_xyz = modulo(nx_o, 2)
             bk = cm_key(b_xyz(1), b_xyz(2), b_xyz(3))
             n_loc = n_loc + 1
             loc_k(n_loc) = ior(ishft(bk, 3), int(oct_xyz(1) + 2*oct_xyz(2) + 4*oct_xyz(3), int64))
          end do
       end do
       deallocate(g_pending_oct(ilevel + 1)%k)
       g_pending_oct(ilevel + 1)%n = 0
       g_has_pending_oct(ilevel + 1) = .false.
    end if

    call gather_global_unique_keys(g_mesh, loc_k, n_loc, glob_k, n_glob)
    deallocate(loc_k)

    ! Store for parent level (ilevel-1) closure
    if (allocated(g_pending_oct(ilevel)%k)) deallocate(g_pending_oct(ilevel)%k)
    if (ilevel > levelmin) then
       g_pending_oct(ilevel)%n = n_glob
       allocate(g_pending_oct(ilevel)%k(max(n_glob, 1)))
       if (n_glob > 0) g_pending_oct(ilevel)%k(1:n_glob) = glob_k(1:n_glob)
       g_has_pending_oct(ilevel) = .true.
    else
       g_pending_oct(ilevel)%n = 0
       g_has_pending_oct(ilevel) = .false.
    end if

    ! Set flag1 = 1 on all 64 cells of every closed octant on ilevel; clear partial/excluded octants
    nflag = 0
    do i = 1, active(ilevel)%ngrid
       igrid = active(ilevel)%igrid(i)
       g(1) = nint((xg(igrid, 1) - skip_loc(1)) * scale_lvl - 0.5d0)
       g(2) = nint((xg(igrid, 2) - skip_loc(2)) * scale_lvl - 0.5d0)
       g(3) = nint((xg(igrid, 3) - skip_loc(3)) * scale_lvl - 0.5d0)
       b_xyz = g / 4
       oct_xyz = modulo(g, 4) / 2
       bk = cm_key(b_xyz(1), b_xyz(2), b_xyz(3))
       ok_key = ior(ishft(bk, 3), int(oct_xyz(1) + 2*oct_xyz(2) + 4*oct_xyz(3), int64))
       if (n_glob > 0 .and. find_key(glob_k, n_glob, ok_key) > 0) then
          do ind = 1, twotondim
             flag1(ICELL_OF(igrid, ind)) = 1
          end do
          nflag = nflag + twotondim
       else
          do ind = 1, twotondim
             flag1(ICELL_OF(igrid, ind)) = 0
          end do
       end if
    end do
    deallocate(glob_k)
    call make_virtual_fine_int(flag1(1), ilevel)
  end subroutine fdm_fine_close_level_flags

  ! ================================================================
  ! 4th-degree prolongation & cubic restriction remeshing
  ! ================================================================
  subroutine fdm_fine_pre_remesh()
    use fdm_commons, only: fdm_remesh_in_progress, hbar_code
    integer :: lv, b, i, j, k, low_f
    real(dp), allocatable :: z_re(:,:,:,:), z_im(:,:,:,:), known_fl(:,:,:,:)
    call fdm_fine_rebuild_from_ramses(.false., .true.)
    call fdm_fine_sync_from_ramses(.true.)
    g_remesh_mass_before = mesh_mass(g_mesh)
    if (g_mesh%first_wave > g_mesh%base) then
       low_f = g_mesh%first_wave - 1
       if (g_mesh%top >= g_mesh%first_wave) then
          allocate(z_re(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_f)%nb, 1)))
          allocate(z_im(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_f)%nb, 1)))
          allocate(known_fl(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_f)%nb, 1)))
          call fluid_wave(g_mesh, hbar_code, z_re, z_im)
          call fluid_covered(g_mesh, z_re, z_im)
          call fluid_extend(g_mesh, hbar_code, z_re, z_im, known_fl)
          associate(LL => g_mesh%lev(low_f))
            do b = 1, LL%nb
               if (LL%cv(b) == 0_int64) cycle
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        if (.not. is_leaf_cell(LL%cv(b), i, j, k)) then
                           LL%psi_re(i,j,k,b) = z_re(i,j,k,b)**2 + z_im(i,j,k,b)**2
                        end if
                     end do
                  end do
               end do
            end do
          end associate
          deallocate(z_re, z_im, known_fl)
       end if
       do lv = min(g_mesh%top, low_f), g_mesh%base + 1, -1
          call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_re, g_mesh%lev(lv - 1)%psi_re)
          call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_im, g_mesh%lev(lv - 1)%psi_im)
       end do
    else
       do lv = g_mesh%top, g_mesh%base + 1, -1
          call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_re, g_mesh%lev(lv - 1)%psi_re)
          call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_im, g_mesh%lev(lv - 1)%psi_im)
       end do
    end if
    do lv = 1, MAX_LEV
       if (allocated(g_snap(lv)%key)) deallocate(g_snap(lv)%key)
       if (allocated(g_snap(lv)%re)) deallocate(g_snap(lv)%re)
       if (allocated(g_snap(lv)%im)) deallocate(g_snap(lv)%im)
       g_snap(lv)%nb = 0
    end do
    ! Snapshot base and all fine levels so remesh/LB restores surviving blocks verbatim
    do lv = g_mesh%base, g_mesh%top
       associate(L => g_mesh%lev(lv))
         g_snap(lv)%nb = L%nb
         allocate(g_snap(lv)%key(max(L%nb, 1)))
         allocate(g_snap(lv)%re(0:NB-1, 0:NB-1, 0:NB-1, max(L%nb, 1)))
         allocate(g_snap(lv)%im(0:NB-1, 0:NB-1, 0:NB-1, max(L%nb, 1)))
         if (L%nb > 0) then
            g_snap(lv)%key(1:L%nb) = L%key(1:L%nb)
            do b = 1, L%nb
               g_snap(lv)%re(:,:,:,b) = L%psi_re(0:NB-1, 0:NB-1, 0:NB-1, b)
               g_snap(lv)%im(:,:,:,b) = L%psi_im(0:NB-1, 0:NB-1, 0:NB-1, b)
            end do
         end if
       end associate
    end do
    g_have_snap = .true.
    fdm_remesh_in_progress = .true.
  end subroutine fdm_fine_pre_remesh

  subroutine restore_blocks_from_snap(M, lv, snap, target_re, target_im)
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: lv
    type(block_snap_t), intent(in) :: snap
    real(dp), intent(inout) :: target_re(LO:HI, LO:HI, LO:HI, *)
    real(dp), intent(inout) :: target_im(LO:HI, LO:HI, LO:HI, *)
    integer, allocatable :: dst(:)
    real(dp), allocatable :: sdat(:,:), rdat(:,:)
    integer(int64), allocatable :: sk(:), rk(:)
    integer :: i, nr, b

    associate(L => M%lev(lv))
      allocate(sk(max(snap%nb, 1)), dst(max(snap%nb, 1)), sdat(2*NB3, max(snap%nb, 1)))
      do i = 1, snap%nb
         sk(i) = snap%key(i)
         dst(i) = owner_of(L%cut, M%nrank, sk(i))
         sdat(1:NB3, i) = reshape(snap%re(:,:,:,i), [NB3])
         sdat(NB3+1:2*NB3, i) = reshape(snap%im(:,:,:,i), [NB3])
      end do
      call route_records_dp(M, sk, sdat, dst, snap%nb, 2*NB3, rk, rdat, nr)
      do i = 1, nr
         b = find_key(L%key, L%nb, rk(i))
         if (b > 0) then
            target_re(0:NB-1, 0:NB-1, 0:NB-1, b) = reshape(rdat(1:NB3, i), [NB, NB, NB])
            target_im(0:NB-1, 0:NB-1, 0:NB-1, b) = reshape(rdat(NB3+1:2*NB3, i), [NB, NB, NB])
         end if
      end do
      deallocate(sk, dst, sdat, rk, rdat)
    end associate
  end subroutine restore_blocks_from_snap

  subroutine fdm_fine_post_remesh(skip_rescale)
    use amr_parameters, only: fdm_remesh_rescale
    use fdm_commons, only: fdm_remesh_in_progress, fdm_remesh_loss, hbar_code
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    logical, intent(in), optional :: skip_rescale
    logical :: do_scale, changed
    integer :: lv, b, old_top, info
    real(dp) :: mass_now, fac
    integer(int64), allocatable :: old_keys(:)
    integer :: old_nb, diff_loc, diff_glob

    do_scale = .true.
    g_step_valid = .false.
    if (present(skip_rescale)) do_scale = .not. skip_rescale
    if (.not. g_have_snap) then
       call fdm_fine_init_from_ramses()
       fdm_remesh_in_progress = .false.
       return
    end if

    call fdm_fine_rebuild_from_ramses(.true., .true.)

    ! Check whether block keys changed at any level (skip interpolation/rescale if identical)
    diff_loc = 0
    do lv = g_mesh%base, MAX_LEV
       if (lv <= g_mesh%top) then
          if (g_snap(lv)%nb /= g_mesh%lev(lv)%nb) then
             diff_loc = 1
          else if (g_snap(lv)%nb > 0) then
             if (any(g_snap(lv)%key(1:g_snap(lv)%nb) /= g_mesh%lev(lv)%key(1:g_mesh%lev(lv)%nb))) diff_loc = 1
          end if
       else if (g_snap(lv)%nb /= 0) then
          diff_loc = 1
       end if
    end do
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(diff_loc, diff_glob, 1, MPI_INTEGER, MPI_MAX, g_mesh%comm, info)
#else
    diff_glob = diff_loc
#endif
    changed = (diff_glob /= 0)

    if (.not. changed) then
       do lv = g_mesh%base, g_mesh%top
          if (g_snap(lv)%nb > 0) then
             do b = 1, g_snap(lv)%nb
                g_mesh%lev(lv)%psi_re(0:NB-1,0:NB-1,0:NB-1,b) = g_snap(lv)%re(:,:,:,b)
                g_mesh%lev(lv)%psi_im(0:NB-1,0:NB-1,0:NB-1,b) = g_snap(lv)%im(:,:,:,b)
             end do
          end if
       end do
       call fdm_fine_sync_to_ramses(.false.)
       do lv = 1, MAX_LEV
          if (allocated(g_snap(lv)%key)) deallocate(g_snap(lv)%key)
          if (allocated(g_snap(lv)%re)) deallocate(g_snap(lv)%re)
          if (allocated(g_snap(lv)%im)) deallocate(g_snap(lv)%im)
          g_snap(lv)%nb = 0
       end do
       g_have_snap = .false.
       fdm_remesh_in_progress = .false.
       return
    end if

    ! Restore base level verbatim from snapshot (preserves cubic-restricted parents)
    call restore_blocks_from_snap(g_mesh, g_mesh%base, g_snap(g_mesh%base), &
         g_mesh%lev(g_mesh%base)%psi_re, g_mesh%lev(g_mesh%base)%psi_im)

    ! Prolongate 4th-degree polynomials down from base, then overwrite surviving blocks verbatim
    do lv = g_mesh%base + 1, g_mesh%top
       if (lv - 1 < g_mesh%first_wave) then
          associate(P => g_mesh%lev(lv - 1))
            do b = 1, P%nb
               P%psi_re(0:NB-1,0:NB-1,0:NB-1,b) = sqrt(max(P%psi_re(0:NB-1,0:NB-1,0:NB-1,b), 0.0d0))
            end do
            call cm_exchange(g_mesh, lv - 1, P%psi_re, CM_A2)
            call cm_exchange(g_mesh, lv - 1, P%psi_im, CM_A2)
            call cm_interpolate_centre(g_mesh, lv, P%psi_re, g_mesh%lev(lv)%psi_re)
            call cm_interpolate_centre(g_mesh, lv, P%psi_im, g_mesh%lev(lv)%psi_im)
            do b = 1, P%nb
               P%psi_re(0:NB-1,0:NB-1,0:NB-1,b) = P%psi_re(0:NB-1,0:NB-1,0:NB-1,b)**2
            end do
          end associate
          if (lv < g_mesh%first_wave) then
             call from_amplitude_level(g_mesh, lv, 1.0d0, 1.0d0)
          else
             call from_amplitude_level(g_mesh, lv, 1.0d0, 1.0d0 / hbar_code)
          end if
       else
          call cm_exchange(g_mesh, lv - 1, g_mesh%lev(lv - 1)%psi_re, CM_A2)
          call cm_exchange(g_mesh, lv - 1, g_mesh%lev(lv - 1)%psi_im, CM_A2)
          call cm_interpolate_centre(g_mesh, lv, g_mesh%lev(lv - 1)%psi_re, g_mesh%lev(lv)%psi_re)
          call cm_interpolate_centre(g_mesh, lv, g_mesh%lev(lv - 1)%psi_im, g_mesh%lev(lv)%psi_im)
       end if
       if (g_snap(lv)%nb > 0 .or. g_mesh%nrank > 1) then
          call restore_blocks_from_snap(g_mesh, lv, g_snap(lv), &
               g_mesh%lev(lv)%psi_re, g_mesh%lev(lv)%psi_im)
       end if
    end do

    ! Record remesh mass defect; only rescale globally when fdm_remesh_rescale=.true.
    if (do_scale .and. g_remesh_mass_before > 0.0d0) then
       mass_now = mesh_mass(g_mesh)
       if (mass_now > 0.0d0) then
          fdm_remesh_loss = max(fdm_remesh_loss, abs(mass_now / g_remesh_mass_before - 1.0d0))
          if (fdm_remesh_rescale) then
             fac = sqrt(g_remesh_mass_before / mass_now)
             call scale_all_field(g_mesh, fac)
          end if
       end if
    end if

    call fdm_fine_sync_to_ramses(.true.)

    do lv = 1, MAX_LEV
       if (allocated(g_snap(lv)%key)) deallocate(g_snap(lv)%key)
       if (allocated(g_snap(lv)%re)) deallocate(g_snap(lv)%re)
       if (allocated(g_snap(lv)%im)) deallocate(g_snap(lv)%im)
       g_snap(lv)%nb = 0
    end do
    g_have_snap = .false.
    fdm_remesh_in_progress = .false.
  end subroutine fdm_fine_post_remesh

  ! ================================================================
  ! Smooth (amp, theta) bootstrap prolongation for initial Grafic IC
  ! ================================================================
  subroutine fdm_fine_store_base_amp_theta()
    integer :: b
    call fdm_fine_rebuild_from_ramses(.true., .true.)
    call fdm_fine_sync_from_ramses(.false.)
    associate(BL => g_mesh%lev(g_mesh%base))
      if (allocated(g_base_amp)) deallocate(g_base_amp)
      if (allocated(g_base_theta)) deallocate(g_base_theta)
      allocate(g_base_amp(LO:HI, LO:HI, LO:HI, max(BL%nb, 1)))
      allocate(g_base_theta(LO:HI, LO:HI, LO:HI, max(BL%nb, 1)))
      g_base_amp = 0.0d0; g_base_theta = 0.0d0
      do b = 1, BL%nb
         g_base_amp(0:NB-1,0:NB-1,0:NB-1,b) = sqrt(BL%psi_re(0:NB-1,0:NB-1,0:NB-1,b)**2 + BL%psi_im(0:NB-1,0:NB-1,0:NB-1,b)**2)
         g_base_theta(0:NB-1,0:NB-1,0:NB-1,b) = atan2(BL%psi_im(0:NB-1,0:NB-1,0:NB-1,b), BL%psi_re(0:NB-1,0:NB-1,0:NB-1,b))
      end do
      g_have_base_init = .true.
    end associate
  end subroutine fdm_fine_store_base_amp_theta

  subroutine fdm_fine_store_base_amp_theta_cell(amp_arr, th_arr)
    real(dp), intent(in) :: amp_arr(:), th_arr(:)
    call fdm_fine_rebuild_from_ramses(.true., .true.)
    associate(BL => g_mesh%lev(g_mesh%base))
      if (allocated(g_base_amp)) deallocate(g_base_amp)
      if (allocated(g_base_theta)) deallocate(g_base_theta)
      allocate(g_base_amp(LO:HI, LO:HI, LO:HI, max(BL%nb, 1)))
      allocate(g_base_theta(LO:HI, LO:HI, LO:HI, max(BL%nb, 1)))
      g_base_amp = 0.0d0; g_base_theta = 0.0d0
      call sync_scalar_to_block(g_mesh, g_mesh%base, amp_arr, g_base_amp, .false.)
      call sync_scalar_to_block(g_mesh, g_mesh%base, th_arr, g_base_theta, .false.)
      g_have_base_init = .true.
    end associate
  end subroutine fdm_fine_store_base_amp_theta_cell

  subroutine fdm_fine_clear_base_amp_theta()
    if (allocated(g_base_amp)) deallocate(g_base_amp)
    if (allocated(g_base_theta)) deallocate(g_base_theta)
    g_have_base_init = .false.
  end subroutine fdm_fine_clear_base_amp_theta

  subroutine fdm_fine_apply_base_amp_theta(target_mass)
    use fdm_commons, only: fdm_remesh_loss, hbar_code, fdm_turns
    real(dp), intent(in) :: target_mass
    type(level_pad_t) :: amp(MAX_LEV), th(MAX_LEV)
    integer :: lv, b, i, j, k, xyz(3)
    real(dp) :: mass_now, fac, xw(3), turn_v

    if (.not. g_have_base_init) return
    call fdm_fine_rebuild_from_ramses(.true., .true.)
    g_mesh%turns = fdm_turns
    call alloc_level_pad(g_mesh, amp)
    call alloc_level_pad(g_mesh, th)
    amp(g_mesh%base)%a = g_base_amp
    th(g_mesh%base)%a = g_base_theta
    do lv = g_mesh%base + 1, g_mesh%top
       call cm_exchange(g_mesh, lv - 1, amp(lv - 1)%a, CM_A2)
       call cm_exchange(g_mesh, lv - 1, th(lv - 1)%a, CM_A2)
       call cm_interpolate_centre(g_mesh, lv, amp(lv - 1)%a, amp(lv)%a)
       call cm_interpolate_centre(g_mesh, lv, th(lv - 1)%a, th(lv)%a)
    end do
    do lv = g_mesh%base, g_mesh%top
       associate(L => g_mesh%lev(lv))
         do b = 1, L%nb
            if (lv < g_mesh%first_wave) then
               L%psi_re(0:NB-1,0:NB-1,0:NB-1,b) = max(amp(lv)%a(0:NB-1,0:NB-1,0:NB-1,b), 0.0d0)**2
               L%psi_im(0:NB-1,0:NB-1,0:NB-1,b) = th(lv)%a(0:NB-1,0:NB-1,0:NB-1,b) * hbar_code
            else
               call cm_key_xyz(L%key(b), xyz)
               do k = 0, NB - 1
                  xw(3) = (dble(NB*xyz(3) + k) + 0.5d0) * L%h / g_mesh%boxlen_eff
                  do j = 0, NB - 1
                     xw(2) = (dble(NB*xyz(2) + j) + 0.5d0) * L%h / g_mesh%boxlen_eff
                     do i = 0, NB - 1
                        xw(1) = (dble(NB*xyz(1) + i) + 0.5d0) * L%h / g_mesh%boxlen_eff
                        turn_v = dble(g_mesh%turns(1))*xw(1) + dble(g_mesh%turns(2))*xw(2) + dble(g_mesh%turns(3))*xw(3)
                        L%psi_re(i,j,k,b) = max(amp(lv)%a(i,j,k,b), 0.0d0) * cos(th(lv)%a(i,j,k,b) + TWOPI_DP * turn_v)
                        L%psi_im(i,j,k,b) = max(amp(lv)%a(i,j,k,b), 0.0d0) * sin(th(lv)%a(i,j,k,b) + TWOPI_DP * turn_v)
                     end do
                  end do
               end do
            end if
         end do
       end associate
    end do
    call free_level_pad(g_mesh, amp)
    call free_level_pad(g_mesh, th)
    if (target_mass > 0.0d0) then
       mass_now = mesh_mass(g_mesh)
       if (mass_now > 0.0d0) then
          fdm_remesh_loss = abs(mass_now / target_mass - 1.0d0)
          fac = sqrt(target_mass / mass_now)
          call scale_all_field(g_mesh, fac)
       end if
    end if
    call fdm_fine_sync_to_ramses(.true.)
  end subroutine fdm_fine_apply_base_amp_theta

  subroutine fdm_fine_audit_operator()
    use amr_commons, only: myid
    real(dp) :: null_d, lin_d, herm_e
    if (.not. g_mesh%initialized) call fdm_fine_init_from_ramses()
    call mesh_audit(g_mesh, null_d, lin_d, herm_e)
    if (myid == 1) then
       write(*,'(A,I2,A,ES10.3,A,ES10.3,A,ES10.3)') &
            ' FDM_FINE_AUDIT: top_lv=', g_mesh%top, &
            ' null_defect=', null_d, ' vol_defect=', lin_d, ' herm_err=', herm_e
    end if
    if (null_d > 1.0d-12 .or. lin_d > 1.0d-12 .or. herm_e > 1.0d-13) then
       if (myid == 1) write(*,'(A)') 'ERROR: fdm_fine_wave composite operator failed algebraic audit'
       call clean_stop
    end if
  end subroutine fdm_fine_audit_operator

  subroutine fdm_fine_diagnostics()
    use amr_commons, only: myid, cosmo, omega_m, aexp, sink
    use fdm_commons, only: fdm_remesh_loss, fdm_fast_share, fdm_last_cheb_terms, &
         hbar_code, fdm_bohr_cells
    use pm_commons, only: nsink, msink
    real(dp) :: mass, kin, pot, rho_max, fast, heavy, m_tot_bh, bohr_bin, factG
    call fdm_fine_totals(mass, kin, pot, rho_max, fast)
    fdm_fast_share = fast
    fdm_bohr_cells = 0.0d0
    bohr_bin = 0.0d0
    if (sink .and. nsink > 0) then
       heavy = maxval(msink(1:nsink))
       m_tot_bh = sum(msink(1:nsink))
       if (heavy > 0.0d0 .and. g_mesh%lev(g_mesh%top)%h > 0.0d0) then
          if (cosmo) then
             factG = (3.0d0 / (8.0d0 * PI_DP)) * omega_m * aexp
          else
             factG = 1.0d0
          end if
          fdm_bohr_cells = (hbar_code * hbar_code / max(factG * heavy, 1.0d-300)) / &
               g_mesh%lev(g_mesh%top)%h
          bohr_bin = (hbar_code * hbar_code / max(factG * m_tot_bh, 1.0d-300)) / &
               g_mesh%lev(g_mesh%top)%h
       end if
    end if
    if (myid == 1) then
       if (fdm_bohr_cells > 0.0d0) then
          write(*,'(A,ES20.12,A,ES12.4,A,ES12.4,A,ES10.3,A,ES10.3,A,I0,A,I2,A,F8.3,A,F8.3)') &
               ' FDM: M_tot=', mass, '  rho_max=', rho_max, '  E_kin=', kin, &
               '  fast=', fast, '  remesh_loss=', fdm_remesh_loss, &
               '  cheb=', fdm_last_cheb_terms, '  top_lv=', g_mesh%top, &
               '  bohr_bin=', bohr_bin, '  bohr_single=', fdm_bohr_cells
          if (bohr_bin < 4.0d0) then
             write(*,'(A,F6.3,A)') ' FDM WARNING: binary Bohr radius resolved by only ', &
                  bohr_bin, ' finest cells (< 4.0)'
          end if
       else
          write(*,'(A,ES20.12,A,ES12.4,A,ES12.4,A,ES10.3,A,ES10.3,A,I0,A,I2)') &
               ' FDM: M_tot=', mass, '  rho_max=', rho_max, '  E_kin=', kin, &
               '  fast=', fast, '  remesh_loss=', fdm_remesh_loss, &
               '  cheb=', fdm_last_cheb_terms, '  top_lv=', g_mesh%top
       end if
       if (fast > 0.01d0) then
          write(*,'(A,F6.2,A)') ' FDM WARNING: unresolved fast_share = ', 100.0d0*fast, '%'
       end if
    end if
  end subroutine fdm_fine_diagnostics

  ! ================================================================
  ! Sidecar state persistence (FDM_FINE_STATE_V1)
  ! ================================================================
  subroutine fdm_fine_write_state(fileloc)
    use amr_commons, only: fdm_fluid_levels
    use fdm_commons, only: fdm_turns, fdm_norm_init, fdm_remesh_loss, fdm_pending_dt_sink
    character(len=*), intent(in) :: fileloc
    integer :: ilun, ios, npts, ip
    ilun = 94
    open(unit=ilun, file=trim(fileloc), status='replace', form='formatted', action='write', iostat=ios)
    if (ios /= 0) then
       write(*,'(A,A,A,I0)') 'ERROR: cannot write FDM fine state sidecar ', trim(fileloc), ' iostat=', ios
       call clean_stop
    end if
    write(ilun,'(A)') 'FDM_FINE_STATE_V1'
    write(ilun,'(I0)') fdm_fluid_levels
    write(ilun,'(3(1X,I0))') fdm_turns(1:3)
    write(ilun,'(ES26.17E3)') fdm_norm_init
    write(ilun,'(ES26.17E3)') fdm_remesh_loss
    write(ilun,'(ES26.17E3)') fdm_pending_dt_sink
    write(ilun,'(I0)') g_mesh%n_zoom
    npts = g_mesh%n_zoom * CL_FDM_TRACE**3
    if (npts > 0 .and. allocated(g_mesh%trace)) then
       do ip = 1, npts
          write(ilun,'(6(1X,ES26.17E3))') g_mesh%trace(1:6, ip)
       end do
    end if
    close(ilun)
  end subroutine fdm_fine_write_state

  subroutine fdm_fine_read_state(fileloc)
    use amr_commons, only: myid, fdm_fluid_levels
    use fdm_commons, only: fdm_turns, fdm_norm_init, fdm_remesh_loss, fdm_pending_dt_sink
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    character(len=*), intent(in) :: fileloc
    integer :: ilun, ios, saved_fl, npts, ip, info, found_i, err_i
    character(len=32) :: magic
    real(dp) :: scalars(3)

    found_i = 0; err_i = 0
    saved_fl = 0; fdm_turns = 0; fdm_norm_init = 0.0d0
    fdm_remesh_loss = 0.0d0; fdm_pending_dt_sink = 0.0d0
    g_mesh%n_zoom = 0
    if (allocated(g_mesh%trace)) deallocate(g_mesh%trace)

    block
      logical :: ex
      if (myid == 1) then
         inquire(file=trim(fileloc), exist=ex)
         if (.not. ex) then
            found_i = 0
            if (fdm_fluid_levels > 0) then
               write(*,'(A,A)') 'ERROR: missing required FDM fine state sidecar ', trim(fileloc)
               err_i = 1
            else
               write(*,'(A,A)') 'WARNING: legacy checkpoint lacks FDM fine state sidecar ', trim(fileloc)
            end if
         else
            found_i = 1
            ilun = 95
            open(unit=ilun, file=trim(fileloc), status='old', form='formatted', action='read', iostat=ios)
            if (ios /= 0) then
               write(*,'(A,A,A,I0)') 'ERROR: cannot open FDM fine state sidecar ', trim(fileloc), ' iostat=', ios
               err_i = 1
            else
               read(ilun,'(A)', iostat=ios) magic
               if (ios /= 0 .or. trim(magic) /= 'FDM_FINE_STATE_V1') then
                  write(*,'(A,A)') 'ERROR: invalid FDM fine state header in ', trim(fileloc)
                  err_i = 1
               else
                  read(ilun,*,iostat=ios) saved_fl
                  read(ilun,*,iostat=ios) fdm_turns(1:3)
                  read(ilun,*,iostat=ios) fdm_norm_init
                  read(ilun,*,iostat=ios) fdm_remesh_loss
                  read(ilun,*,iostat=ios) fdm_pending_dt_sink
                  read(ilun,*,iostat=ios) g_mesh%n_zoom
                  if (ios /= 0) then
                     write(*,'(A,A)') 'ERROR: truncated FDM fine state sidecar ', trim(fileloc)
                     err_i = 1
                  else if (saved_fl /= fdm_fluid_levels) then
                     write(*,'(A,I0,A,I0)') 'ERROR: fdm_fluid_levels mismatch on restart: checkpoint=', &
                          saved_fl, ' namelist=', fdm_fluid_levels
                     err_i = 1
                  else if (g_mesh%n_zoom < 0 .or. g_mesh%n_zoom > CL_FDM_ZOOM_MAX) then
                     write(*,'(A,I0)') 'ERROR: invalid n_zoom in sidecar: ', g_mesh%n_zoom
                     err_i = 1
                  else
                     npts = g_mesh%n_zoom * CL_FDM_TRACE**3
                     if (npts > 0) then
                        allocate(g_mesh%trace(6, npts))
                        do ip = 1, npts
                           read(ilun,*,iostat=ios) g_mesh%trace(1:6, ip)
                           if (ios /= 0) then
                              write(*,'(A,A)') 'ERROR: truncated zoom trace in ', trim(fileloc)
                              err_i = 1
                              exit
                           end if
                        end do
                     end if
                  end if
               end if
               close(ilun)
            end if
         end if
      end if
    end block
#ifndef WITHOUTMPI
    call MPI_BCAST(err_i, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
    if (err_i /= 0) call clean_stop
    call MPI_BCAST(found_i, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
    if (found_i == 1) then
       call MPI_BCAST(fdm_turns, 3, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
       if (myid == 1) scalars = [fdm_norm_init, fdm_remesh_loss, fdm_pending_dt_sink]
       call MPI_BCAST(scalars, 3, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
       if (myid /= 1) then
          fdm_norm_init = scalars(1)
          fdm_remesh_loss = scalars(2)
          fdm_pending_dt_sink = scalars(3)
       end if
       call MPI_BCAST(g_mesh%n_zoom, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
       npts = g_mesh%n_zoom * CL_FDM_TRACE**3
       if (npts > 0) then
          if (myid /= 1) allocate(g_mesh%trace(6, npts))
          call MPI_BCAST(g_mesh%trace, 6 * npts, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
       end if
    end if
#else
    if (err_i /= 0) call clean_stop
#endif
    g_mesh%turns = fdm_turns
    if (fdm_norm_init > 0.0d0) g_mesh%mean_mass = fdm_norm_init
    g_mesh%started = (found_i == 1)
    if (g_mesh%n_zoom > 0 .and. g_mesh%initialized) call zoom_update_bounds(g_mesh)
  end subroutine fdm_fine_read_state

  ! ================================================================
  ! Multi-level Grafic2 Zoom IC & Co-Moving Region Tracers (cl_fdm_zoom.c)
  ! ================================================================
  logical function fdm_zoom_is_active() result(yes)
    yes = g_zoom_ic%active
  end function fdm_zoom_is_active

  subroutine fdm_zoom_free_ic()
    integer :: lv
    g_zoom_ic%active = .false.
    g_zoom_ic%n_lev = 0
    g_zoom_ic%n_pt = 0
    g_zoom_ic%have_speed = .false.
    if (allocated(g_zoom_ic%pt_x)) deallocate(g_zoom_ic%pt_x)
    if (allocated(g_zoom_ic%pt_u)) deallocate(g_zoom_ic%pt_u)
    if (allocated(g_zoom_ic%pt_w)) deallocate(g_zoom_ic%pt_w)
    if (allocated(g_zoom_ic%pt_lev)) deallocate(g_zoom_ic%pt_lev)
    if (allocated(g_zoom_ic%raw_trace)) deallocate(g_zoom_ic%raw_trace)
    do lv = 1, MAX_LEV
       if (allocated(g_zoom_ic%zoom_speed(lv)%a)) deallocate(g_zoom_ic%zoom_speed(lv)%a)
    end do
  end subroutine fdm_zoom_free_ic

  pure function zoom_rise(t) result(r)
    real(dp), intent(in) :: t
    real(dp) :: r
    if (t <= 0.0d0) then
       r = 0.0d0
    else if (t >= 1.0d0) then
       r = 1.0d0
    else
       r = t**4 * (35.0d0 + t * (-84.0d0 + t * (70.0d0 - 20.0d0 * t)))
    end if
  end function zoom_rise

  pure function zoom_box_weight(lv_z, q_frac) result(w)
    integer, intent(in) :: lv_z
    real(dp), intent(in) :: q_frac(3)
    real(dp) :: w, x, edge_w, denom
    integer :: a, n_a, all_a
    w = 1.0d0
    all_a = g_zoom_ic%patch_all(lv_z)
    edge_w = (ZOOM_REACH + 1.0d0) * g_zoom_ic%patch_wide(lv_z)
    do a = 1, 3
       n_a = g_zoom_ic%patch_n(a, lv_z)
       if (n_a >= all_a) cycle
       x = q_frac(a) - (g_zoom_ic%patch_lo(a, lv_z) + 0.5d0 * dble(n_a) / dble(all_a))
       x = (x - dnint(x)) * dble(all_a)
       denom = max(1.0d0, min(8.0d0, 0.5d0 * dble(n_a) - edge_w))
       w = w * zoom_rise((0.5d0 * dble(n_a) - abs(x) - edge_w) / denom)
    end do
  end function zoom_box_weight

  pure function zoom_kernel(t) result(b)
    real(dp), intent(in) :: t
    real(dp) :: b, x, y, y2
    real(dp), parameter :: CK(0:4) = [1.0d0, -8.0d0, 28.0d0, -56.0d0, 70.0d0]
    integer :: j
    x = -abs(t)
    b = 0.0d0
    do j = 0, 4
       y = x + 4.0d0 - dble(j)
       if (y <= 0.0d0) exit
       y2 = y * y
       b = b + CK(j) * y * y2 * (y2 * (y2 / 5040.0d0 - 1.0d0 / 360.0d0) + 7.0d0 / 720.0d0)
    end do
  end function zoom_kernel

  subroutine zoom_update_bounds(M)
    type(fine_mesh_t), intent(inout) :: M
    integer :: z, a, i, base_i
    real(dp) :: lo_b(3), hi_b(3), h_z, p_a
    do z = 1, M%n_zoom
       lo_b = 1.0d300
       hi_b = -1.0d300
       base_i = (z - 1) * CL_FDM_TRACE3
       do i = 1, CL_FDM_TRACE3
          do a = 1, 3
             p_a = M%trace(a, base_i + i) / M%boxlen_eff
             lo_b(a) = min(lo_b(a), p_a)
             hi_b(a) = max(hi_b(a), p_a)
          end do
       end do
       h_z = (M%lev(M%base)%h / M%boxlen_eff) / dble(2**z)
       do a = 1, 3
          M%zoom_box(a, 1, z) = lo_b(a) - h_z
          M%zoom_box(a, 2, z) = hi_b(a) + h_z
       end do
    end do
  end subroutine zoom_update_bounds

  pure function zoom_reaches(M, lv, b_xyz, e_oct, z_idx, more_frac) result(yes)
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: lv, b_xyz(3), e_oct, z_idx
    real(dp), intent(in) :: more_frac
    logical :: yes
    integer :: a
    real(dp) :: h_f, d, half
    h_f = M%lev(lv)%h / M%boxlen_eff
    yes = .true.
    do a = 1, 3
       d = (dble(NB * b_xyz(a) + 4 * iand(ishft(e_oct, -(a - 1)), 1) + 2)) * h_f - &
            0.5d0 * (M%zoom_box(a, 1, z_idx) + M%zoom_box(a, 2, z_idx))
       half = 0.5d0 * (M%zoom_box(a, 2, z_idx) - M%zoom_box(a, 1, z_idx)) + 2.0d0 * h_f + more_frac
       if (half < 0.5d0 .and. abs(d - dnint(d)) >= half) then
          yes = .false.
          return
       end if
    end do
  end function zoom_reaches

  pure function zoom_rule_fn(M, lv, b_xyz, e_oct) result(rule)
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: lv, b_xyz(3), e_oct
    integer :: rule, up, z
    real(dp) :: h_f, more
    if (M%n_zoom <= 0) then
       rule = 0
       return
    end if
    up = lv - M%base
    h_f = M%lev(lv)%h / M%boxlen_eff
    do z = up + 1, M%n_zoom
       more = merge(4.0d0 * h_f, 0.0d0, z > up + 1)
       if (zoom_reaches(M, lv, b_xyz, e_oct, z, more)) then
          rule = 1
          return
       end if
    end do
    if (zoom_reaches(M, lv, b_xyz, e_oct, M%n_zoom, 0.0d0)) then
       rule = 0
    else
       rule = -1
    end if
  end function zoom_rule_fn

  subroutine zoom_drift(M, dtau)
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: dtau
    integer :: npts, i
    if (M%n_zoom <= 0 .or. dtau == 0.0d0 .or. .not. allocated(M%trace)) return
    npts = M%n_zoom * CL_FDM_TRACE3
    do i = 1, npts
       M%trace(1:3, i) = M%trace(1:3, i) + dtau * M%trace(4:6, i)
    end do
    call zoom_update_bounds(M)
  end subroutine zoom_drift

  subroutine zoom_kick(M, dtau)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(inout) :: M
    real(dp), intent(in) :: dtau
    integer :: npts, i, lv, b_xyz(3), c_xyz(3), g_xyz(3), b_idx, d, info
    real(dp) :: xw(3), g_loc(3), phi_s
    real(dp), allocatable :: g_buf(:,:), g_all(:,:)

    if (M%n_zoom <= 0 .or. dtau == 0.0d0 .or. .not. allocated(M%trace)) return
    npts = M%n_zoom * CL_FDM_TRACE3
    allocate(g_buf(3, npts), g_all(3, npts))
    g_buf = 0.0d0
    !$omp parallel do private(xw,lv,d,g_xyz,b_xyz,c_xyz,b_idx,g_loc,phi_s) schedule(dynamic,64)
    do i = 1, npts
       do d = 1, 3
          xw(d) = modulo(M%trace(d, i), M%boxlen_eff)
       end do
       do lv = M%top, M%base, -1
          associate(L => M%lev(lv))
            do d = 1, 3
               g_xyz(d) = min(int(xw(d) / L%h), L%n - 1)
               b_xyz(d) = g_xyz(d) / NB
               c_xyz(d) = modulo(g_xyz(d), NB)
            end do
            b_idx = find_key(L%key, L%nb, cm_key(b_xyz(1), b_xyz(2), b_xyz(3)))
            if (b_idx > 0) then
               if (is_leaf_cell(L%cv(b_idx), c_xyz(1), c_xyz(2), c_xyz(3))) then
                  call sample_phi_5(L%phi(:,:,:,b_idx), L, b_idx, xw, M%boxlen_eff, g_loc, phi_s)
                  g_buf(:, i) = g_loc
               end if
               exit
            end if
          end associate
       end do
    end do
    !$omp end parallel do
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(g_buf, g_all, 3 * npts, MPI_DOUBLE_PRECISION, MPI_SUM, M%comm, info)
#else
    g_all = g_buf
#endif
    do i = 1, npts
       M%trace(4:6, i) = M%trace(4:6, i) + dtau * g_all(:, i)
    end do
    deallocate(g_buf, g_all)
  end subroutine zoom_kick

  subroutine fdm_zoom_load_grafic()
    use amr_commons, only: myid, ncpu, levelmin, nlevelmax_part, initfile, &
         n1, n2, n3, dxini, xoff1, xoff2, xoff3, dfact, vfact, boxlen, boxlen_ini, &
         icoarse_min, icoarse_max
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer :: n_lev, lv, lv_z, a, i1, i2, i3, ng1, ng2, ng3, z_lo, z_hi, info
    integer :: keep_lo(3), keep_hi(3), cap_pt, n_new, t_idx(CL_FDM_TRACE, 3), nt_a(3)
    integer :: c_i, c_j, c_k, t_slot, idx_p, fl_a, la_a, unit_v(3), unit_p(3), unit_r
    logical :: ok_pos, ok_ref, ok_v
    real(dp) :: boxlen_eff, boxlen_mpc, dx_lv_code, vscale, q_f(3), sh_f(3), u_c(3), x_c(3), wt_p
    real(dp) :: edge_w
    real(kind=4), allocatable :: vx_p(:,:), vy_p(:,:), vz_p(:,:), px_p(:,:), py_p(:,:), pz_p(:,:), rf_p(:,:)
    real(dp), allocatable :: tx(:,:), tu(:,:), tw(:)
    integer, allocatable :: tl(:)
    character(len=256) :: fn

    call fdm_zoom_free_ic()
    n_lev = nlevelmax_part - levelmin + 1
    if (n_lev <= 0 .or. n_lev > CL_FDM_ZOOM_MAX) then
       if (myid == 1) write(*,'(A,I0)') 'ERROR: invalid zoom IC level count: ', n_lev
       call clean_stop
    end if
    g_zoom_ic%active = .true.
    g_zoom_ic%n_lev = n_lev
    boxlen_eff = boxlen / dble(icoarse_max - icoarse_min + 1)
    boxlen_mpc = dxini(levelmin) * dble(n1(levelmin))

    do lv_z = 1, n_lev
       lv = levelmin + lv_z - 1
       g_zoom_ic%patch_all(lv_z) = 2**lv
       g_zoom_ic%patch_n(1, lv_z) = n1(lv)
       g_zoom_ic%patch_n(2, lv_z) = n2(lv)
       g_zoom_ic%patch_n(3, lv_z) = n3(lv)
       g_zoom_ic%patch_lo(1, lv_z) = xoff1(lv) / boxlen_mpc
       g_zoom_ic%patch_lo(2, lv_z) = xoff2(lv) / boxlen_mpc
       g_zoom_ic%patch_lo(3, lv_z) = xoff3(lv) / boxlen_mpc
       g_zoom_ic%patch_keep(1, 1:3, lv_z) = 0
       g_zoom_ic%patch_keep(2, 1, lv_z) = n1(lv) - 1
       g_zoom_ic%patch_keep(2, 2, lv_z) = n2(lv) - 1
       g_zoom_ic%patch_keep(2, 3, lv_z) = n3(lv) - 1
       g_zoom_ic%patch_wide(lv_z) = dble(ceiling(dble(g_zoom_ic%patch_all(1)) / dble(2**levelmin) - 1.0d-9))
    end do

    ! Warn if any zoom patch is too narrow for the 7th-degree kernel taper
    if (myid == 1) then
       do lv_z = 2, n_lev
          edge_w = (ZOOM_REACH + 1.0d0) * g_zoom_ic%patch_wide(lv_z)
          do a = 1, 3
             if (g_zoom_ic%patch_n(a, lv_z) < g_zoom_ic%patch_all(lv_z) .and. &
                  0.5d0 * dble(g_zoom_ic%patch_n(a, lv_z)) < edge_w + 4.0d0) then
                write(*,'(A,I0,A,I0,A,I0,A,I0,A)') ' FDM WARNING: zoom IC level ', &
                     levelmin + lv_z - 1, ' is only ', g_zoom_ic%patch_n(a, lv_z), &
                     ' cells wide along axis ', a, '; ', nint(2.0d0 * edge_w + 8.0d0), &
                     ' or more recommended'
             end if
          end do
       end do
    end if

    ! Determine finest-level keep bounding box from ic_refmap (0-based indices)
    lv = nlevelmax_part
    ng1 = n1(lv); ng2 = n2(lv); ng3 = n3(lv)
    keep_lo = [0, 0, 0]; keep_hi = [ng1 - 1, ng2 - 1, ng3 - 1]
    fn = trim(initfile(lv)) // '/ic_refmap'
    inquire(file=trim(fn), exist=ok_ref)
    if (ok_ref .and. myid == 1) then
       keep_lo = [ng1, ng2, ng3]; keep_hi = [-1, -1, -1]
       allocate(rf_p(ng1, ng2))
       unit_r = 71
       open(unit=unit_r, file=trim(fn), form='unformatted', status='old')
       read(unit_r)
       do i3 = 0, ng3 - 1
          read(unit_r) ((rf_p(i1 + 1, i2 + 1), i1 = 0, ng1 - 1), i2 = 0, ng2 - 1)
          do i2 = 0, ng2 - 1
             do i1 = 0, ng1 - 1
                if (rf_p(i1 + 1, i2 + 1) > 0.5_4) then
                   keep_lo(1) = min(keep_lo(1), i1); keep_hi(1) = max(keep_hi(1), i1)
                   keep_lo(2) = min(keep_lo(2), i2); keep_hi(2) = max(keep_hi(2), i2)
                   keep_lo(3) = min(keep_lo(3), i3); keep_hi(3) = max(keep_hi(3), i3)
                end if
             end do
          end do
       end do
       close(unit_r)
       deallocate(rf_p)
       if (keep_hi(1) < keep_lo(1)) then
          keep_lo = [0, 0, 0]; keep_hi = [ng1 - 1, ng2 - 1, ng3 - 1]
       end if
    end if
#ifndef WITHOUTMPI
    call MPI_BCAST(keep_lo, 3, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
    call MPI_BCAST(keep_hi, 3, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
#endif
    g_zoom_ic%patch_keep(1, 1:3, n_lev) = keep_lo
    g_zoom_ic%patch_keep(2, 1:3, n_lev) = keep_hi

    allocate(g_zoom_ic%raw_trace(6, CL_FDM_TRACE3, n_lev))
    g_zoom_ic%raw_trace = 0.0d0

    ! Estimate per-rank storage and allocate dynamically
    cap_pt = 4096
    allocate(g_zoom_ic%pt_x(3, cap_pt), g_zoom_ic%pt_u(3, cap_pt))
    allocate(g_zoom_ic%pt_w(cap_pt), g_zoom_ic%pt_lev(cap_pt))
    g_zoom_ic%n_pt = 0

    do lv_z = 1, n_lev
       lv = levelmin + lv_z - 1
       ng1 = n1(lv); ng2 = n2(lv); ng3 = n3(lv)
       z_lo = (ng3 * (myid - 1)) / ncpu
       z_hi = (ng3 * myid) / ncpu
       dx_lv_code = (0.5d0**lv) * boxlen_eff
       vscale = dfact(lv) * vfact(1) * dx_lv_code / dxini(lv) / vfact(lv)

       fn = trim(initfile(lv)) // '/ic_velcx'
       inquire(file=trim(fn), exist=ok_v)
       if (.not. ok_v) then
          if (myid == 1) write(*,'(A,A)') 'ERROR: missing zoom velocity IC ', trim(fn)
          call clean_stop
       end if
       fn = trim(initfile(lv)) // '/ic_poscx'
       inquire(file=trim(fn), exist=ok_pos)

       allocate(vx_p(ng1, ng2), vy_p(ng1, ng2), vz_p(ng1, ng2))
       if (ok_pos) allocate(px_p(ng1, ng2), py_p(ng1, ng2), pz_p(ng1, ng2))
       if (myid == 1) then
          unit_v = [72, 73, 74]
          open(unit=unit_v(1), file=trim(initfile(lv))//'/ic_velcx', form='unformatted', status='old')
          open(unit=unit_v(2), file=trim(initfile(lv))//'/ic_velcy', form='unformatted', status='old')
          open(unit=unit_v(3), file=trim(initfile(lv))//'/ic_velcz', form='unformatted', status='old')
          do a = 1, 3; read(unit_v(a)); end do
          if (ok_pos) then
             unit_p = [75, 76, 77]
             open(unit=unit_p(1), file=trim(initfile(lv))//'/ic_poscx', form='unformatted', status='old')
             open(unit=unit_p(2), file=trim(initfile(lv))//'/ic_poscy', form='unformatted', status='old')
             open(unit=unit_p(3), file=trim(initfile(lv))//'/ic_poscz', form='unformatted', status='old')
             do a = 1, 3; read(unit_p(a)); end do
          end if
       end if

       do i3 = 0, ng3 - 1
          if (myid == 1) then
             read(unit_v(1)) ((vx_p(i1 + 1, i2 + 1), i1 = 0, ng1 - 1), i2 = 0, ng2 - 1)
             read(unit_v(2)) ((vy_p(i1 + 1, i2 + 1), i1 = 0, ng1 - 1), i2 = 0, ng2 - 1)
             read(unit_v(3)) ((vz_p(i1 + 1, i2 + 1), i1 = 0, ng1 - 1), i2 = 0, ng2 - 1)
             if (ok_pos) then
                read(unit_p(1)) ((px_p(i1 + 1, i2 + 1), i1 = 0, ng1 - 1), i2 = 0, ng2 - 1)
                read(unit_p(2)) ((py_p(i1 + 1, i2 + 1), i1 = 0, ng1 - 1), i2 = 0, ng2 - 1)
                read(unit_p(3)) ((pz_p(i1 + 1, i2 + 1), i1 = 0, ng1 - 1), i2 = 0, ng2 - 1)
             end if
          end if
#ifndef WITHOUTMPI
          call MPI_BCAST(vx_p, ng1 * ng2, MPI_REAL, 0, MPI_COMM_WORLD, info)
          call MPI_BCAST(vy_p, ng1 * ng2, MPI_REAL, 0, MPI_COMM_WORLD, info)
          call MPI_BCAST(vz_p, ng1 * ng2, MPI_REAL, 0, MPI_COMM_WORLD, info)
          if (ok_pos) then
             call MPI_BCAST(px_p, ng1 * ng2, MPI_REAL, 0, MPI_COMM_WORLD, info)
             call MPI_BCAST(py_p, ng1 * ng2, MPI_REAL, 0, MPI_COMM_WORLD, info)
             call MPI_BCAST(pz_p, ng1 * ng2, MPI_REAL, 0, MPI_COMM_WORLD, info)
          end if
#endif
          if (i3 < z_lo .or. i3 >= z_hi) cycle
          ! Precompute tracer z-matches for this plane
          nt_a(3) = 0
          if (lv_z > 1) then
             fl_a = g_zoom_ic%patch_keep(1, 3, lv_z)
             la_a = g_zoom_ic%patch_keep(2, 3, lv_z)
             do c_k = 0, CL_FDM_TRACE - 1
                if (fl_a + (c_k * (la_a - fl_a) + (CL_FDM_TRACE - 1) / 2) / (CL_FDM_TRACE - 1) == i3) then
                   nt_a(3) = nt_a(3) + 1
                   t_idx(nt_a(3), 3) = c_k
                end if
             end do
          end if
          do i2 = 0, ng2 - 1
             nt_a(2) = 0
             if (lv_z > 1 .and. nt_a(3) > 0) then
                fl_a = g_zoom_ic%patch_keep(1, 2, lv_z)
                la_a = g_zoom_ic%patch_keep(2, 2, lv_z)
                do c_j = 0, CL_FDM_TRACE - 1
                   if (fl_a + (c_j * (la_a - fl_a) + (CL_FDM_TRACE - 1) / 2) / (CL_FDM_TRACE - 1) == i2) then
                      nt_a(2) = nt_a(2) + 1
                      t_idx(nt_a(2), 2) = c_j
                   end if
                end do
             end if
             do i1 = 0, ng1 - 1
                q_f(1) = g_zoom_ic%patch_lo(1, lv_z) + (dble(i1) + 0.5d0) / dble(g_zoom_ic%patch_all(lv_z))
                q_f(2) = g_zoom_ic%patch_lo(2, lv_z) + (dble(i2) + 0.5d0) / dble(g_zoom_ic%patch_all(lv_z))
                q_f(3) = g_zoom_ic%patch_lo(3, lv_z) + (dble(i3) + 0.5d0) / dble(g_zoom_ic%patch_all(lv_z))
                u_c(1) = dble(vx_p(i1 + 1, i2 + 1)) * vscale
                u_c(2) = dble(vy_p(i1 + 1, i2 + 1)) * vscale
                u_c(3) = dble(vz_p(i1 + 1, i2 + 1)) * vscale
                if (ok_pos) then
                   sh_f(1) = dble(px_p(i1 + 1, i2 + 1)) / boxlen_ini
                   sh_f(2) = dble(py_p(i1 + 1, i2 + 1)) / boxlen_ini
                   sh_f(3) = dble(pz_p(i1 + 1, i2 + 1)) / boxlen_ini
                else if (vfact(1) > 0.0d0) then
                   sh_f = (u_c / boxlen_eff) / vfact(1)
                else
                   sh_f = 0.0d0
                end if
                x_c = (q_f + sh_f) * boxlen_eff
                if (lv_z > 1) then
                   wt_p = zoom_box_weight(lv_z, q_f)
                   if (nt_a(3) > 0 .and. nt_a(2) > 0) then
                      fl_a = g_zoom_ic%patch_keep(1, 1, lv_z)
                      la_a = g_zoom_ic%patch_keep(2, 1, lv_z)
                      nt_a(1) = 0
                      do c_i = 0, CL_FDM_TRACE - 1
                         if (fl_a + (c_i * (la_a - fl_a) + (CL_FDM_TRACE - 1) / 2) / (CL_FDM_TRACE - 1) == i1) then
                            nt_a(1) = nt_a(1) + 1
                            t_idx(nt_a(1), 1) = c_i
                         end if
                      end do
                      do c_k = 1, nt_a(3)
                         do c_j = 1, nt_a(2)
                            do c_i = 1, nt_a(1)
                               t_slot = (t_idx(c_k, 3) * CL_FDM_TRACE + t_idx(c_j, 2)) * CL_FDM_TRACE + t_idx(c_i, 1) + 1
                               g_zoom_ic%raw_trace(1:3, t_slot, lv_z) = x_c
                               g_zoom_ic%raw_trace(4:6, t_slot, lv_z) = u_c
                            end do
                         end do
                      end do
                   end if
                else
                   wt_p = 1.0d0
                end if
                n_new = g_zoom_ic%n_pt + 1
                if (n_new > cap_pt) then
                   cap_pt = cap_pt + cap_pt / 2
                   allocate(tx(3, cap_pt), tu(3, cap_pt), tw(cap_pt), tl(cap_pt))
                   tx(:, 1:g_zoom_ic%n_pt) = g_zoom_ic%pt_x(:, 1:g_zoom_ic%n_pt)
                   tu(:, 1:g_zoom_ic%n_pt) = g_zoom_ic%pt_u(:, 1:g_zoom_ic%n_pt)
                   tw(1:g_zoom_ic%n_pt) = g_zoom_ic%pt_w(1:g_zoom_ic%n_pt)
                   tl(1:g_zoom_ic%n_pt) = g_zoom_ic%pt_lev(1:g_zoom_ic%n_pt)
                   call move_alloc(tx, g_zoom_ic%pt_x)
                   call move_alloc(tu, g_zoom_ic%pt_u)
                   call move_alloc(tw, g_zoom_ic%pt_w)
                   call move_alloc(tl, g_zoom_ic%pt_lev)
                end if
                idx_p = n_new
                g_zoom_ic%n_pt = n_new
                g_zoom_ic%pt_x(:, idx_p) = x_c
                g_zoom_ic%pt_u(:, idx_p) = u_c
                g_zoom_ic%pt_w(idx_p) = wt_p
                g_zoom_ic%pt_lev(idx_p) = lv_z - 1
             end do
          end do
       end do

       if (myid == 1) then
          do a = 1, 3; close(unit_v(a)); end do
          if (ok_pos) then
             do a = 1, 3; close(unit_p(a)); end do
          end if
       end if
       deallocate(vx_p, vy_p, vz_p)
       if (ok_pos) deallocate(px_p, py_p, pz_p)
    end do

    ! Reduce 16^3 tracer arrays across all ranks and store on g_mesh
    g_mesh%n_zoom = n_lev - 1
    if (allocated(g_mesh%trace)) deallocate(g_mesh%trace)
    if (g_mesh%n_zoom > 0) then
       allocate(g_mesh%trace(6, g_mesh%n_zoom * CL_FDM_TRACE3))
#ifndef WITHOUTMPI
       call MPI_ALLREDUCE(g_zoom_ic%raw_trace(1, 1, 2), g_mesh%trace, &
            6 * g_mesh%n_zoom * CL_FDM_TRACE3, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#else
       g_mesh%trace = reshape(g_zoom_ic%raw_trace(:, :, 2:n_lev), [6, g_mesh%n_zoom * CL_FDM_TRACE3])
#endif
    end if
    if (allocated(g_zoom_ic%raw_trace)) deallocate(g_zoom_ic%raw_trace)
  end subroutine fdm_zoom_load_grafic

  subroutine zoom_route_clouds(M, c_x, c_u, c_w, c_r, c_key, c_dst, n_send, &
       rx, ru, rw, rr, rkey, n_recv)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    real(dp), intent(in) :: c_x(:,:), c_u(:,:), c_w(:), c_r(:)
    integer(int64), intent(in) :: c_key(:)
    integer, intent(in) :: c_dst(:), n_send
    real(dp), allocatable, intent(out) :: rx(:,:), ru(:,:), rw(:), rr(:)
    integer(int64), allocatable, intent(out) :: rkey(:)
    integer, intent(out) :: n_recv
    real(dp), allocatable :: sdat(:,:), rdat(:,:)
    integer :: i
    allocate(sdat(8, max(n_send, 1)))
    do i = 1, n_send
       sdat(1:3, i) = c_x(1:3, i)
       sdat(4:6, i) = c_u(1:3, i)
       sdat(7, i) = c_w(i)
       sdat(8, i) = c_r(i)
    end do
    call route_records_dp(M, c_key, sdat, c_dst, n_send, 8, rkey, rdat, n_recv)
    allocate(rx(3, max(n_recv, 1)), ru(3, max(n_recv, 1)), rw(max(n_recv, 1)), rr(max(n_recv, 1)))
    do i = 1, n_recv
       rx(1:3, i) = rdat(1:3, i)
       ru(1:3, i) = rdat(4:6, i)
       rw(i) = rdat(7, i)
       rr(i) = rdat(8, i)
    end do
    deallocate(sdat, rdat)
  end subroutine zoom_route_clouds

  subroutine zoom_grow_clouds(cap, n_cur, cx, cu, cw, cr, ckey, cdst)
    integer, intent(inout) :: cap
    integer, intent(in) :: n_cur
    real(dp), allocatable, intent(inout) :: cx(:,:), cu(:,:), cw(:), cr(:)
    integer(int64), allocatable, intent(inout) :: ckey(:)
    integer, allocatable, intent(inout) :: cdst(:)
    integer :: new_cap
    real(dp), allocatable :: tx(:,:), tu(:,:), tw(:), tr(:)
    integer(int64), allocatable :: tk(:)
    integer, allocatable :: td(:)
    new_cap = max(2 * cap, 4096)
    allocate(tx(3, new_cap), tu(3, new_cap), tw(new_cap), tr(new_cap), tk(new_cap), td(new_cap))
    if (n_cur > 0) then
       tx(:, 1:n_cur) = cx(:, 1:n_cur)
       tu(:, 1:n_cur) = cu(:, 1:n_cur)
       tw(1:n_cur) = cw(1:n_cur)
       tr(1:n_cur) = cr(1:n_cur)
       tk(1:n_cur) = ckey(1:n_cur)
       td(1:n_cur) = cdst(1:n_cur)
    end if
    call move_alloc(tx, cx); call move_alloc(tu, cu); call move_alloc(tw, cw)
    call move_alloc(tr, cr); call move_alloc(tk, ckey); call move_alloc(td, cdst)
    cap = new_cap
  end subroutine zoom_grow_clouds

  subroutine zoom_add_cloud_to_block(L, b, box_h, full_v, px, pu, pw, pr, f_blk)
    type(fine_level_t), intent(in) :: L
    integer, intent(in) :: b
    real(dp), intent(in) :: box_h, full_v, px(3), pu(3), pw, pr
    real(dp), intent(inout) :: f_blk(0:NB-1, 0:NB-1, 0:NB-1, 5)
    integer :: bo(3), a, i, j, k
    real(dp) :: kf(0:NB-1, 3), d, wyz, m_v, e_v
    call cm_key_xyz(L%key(b), bo)
    do a = 1, 3
       do i = 0, NB - 1
          d = (dble(NB * bo(a) + i) + 0.5d0) * L%h - px(a)
          d = d - box_h * dnint(d / box_h)
          kf(i, a) = zoom_kernel(d / pr)
       end do
    end do
    do k = 0, NB - 1
       do j = 0, NB - 1
          wyz = kf(k, 3) * kf(j, 2) / full_v
          if (wyz == 0.0d0) cycle
          do i = 0, NB - 1
             m_v = wyz * kf(i, 1)
             if (m_v == 0.0d0) cycle
             e_v = m_v * pw
             f_blk(i, j, k, 1) = f_blk(i, j, k, 1) + m_v
             f_blk(i, j, k, 2) = f_blk(i, j, k, 2) + e_v
             f_blk(i, j, k, 3) = f_blk(i, j, k, 3) + e_v * pu(1)
             f_blk(i, j, k, 4) = f_blk(i, j, k, 4) + e_v * pu(2)
             f_blk(i, j, k, 5) = f_blk(i, j, k, 5) + e_v * pu(3)
          end do
       end do
    end do
  end subroutine zoom_add_cloud_to_block

  subroutine zoom_one_lattice(M, i_from, i_to, g_arr)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    type(fine_mesh_t), intent(in) :: M
    integer, intent(in) :: i_from, i_to
    type(level_z5_t), intent(inout) :: g_arr(MAX_LEV)
    real(dp) :: box_h, wide, full_v, c_r, d, all_v, px(3), pu(3), pw
    integer :: most, n_loc, at_i, ip, lv, b, a, q_c, e_o, i, cap_s, n_s, n_r, info
    integer :: lo_b(3), cnt_b(3), x_b(3), bo(3), n_base_bps, p_lv
    integer(int64) :: ky
    real(dp), allocatable :: sx(:,:), su(:,:), sw(:), sr(:)
    integer(int64), allocatable :: skey(:), rkey(:)
    integer, allocatable :: sdst(:), blk(:), first(:), cur(:), ord(:)
    real(dp), allocatable :: rx(:,:), ru(:,:), rw(:), rr(:)
    logical :: is_near

    box_h = M%boxlen_eff
    wide = g_zoom_ic%patch_wide(1)
    full_v = wide * wide * wide
    n_base_bps = M%lev(M%base)%bps
    n_loc = max(0, i_to - i_from)
    most = n_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(n_loc, most, 1, MPI_INTEGER, MPI_MAX, M%comm, info)
#endif
    at_i = 0
    do while (at_i < most)
       cap_s = 4096; n_s = 0
       allocate(sx(3, cap_s), su(3, cap_s), sw(cap_s), sr(cap_s), skey(cap_s), sdst(cap_s))
       do ip = i_from + at_i, min(i_from + at_i + ZOOM_CHUNK, i_to) - 1
          p_lv = g_zoom_ic%pt_lev(ip) + 1
          all_v = dble(g_zoom_ic%patch_all(p_lv))
          px = g_zoom_ic%pt_x(:, ip)
          pu = g_zoom_ic%pt_u(:, ip)
          pw = g_zoom_ic%pt_w(ip)
          c_r = box_h * wide / all_v
          do a = 1, 3
             lo_b(a) = floor((px(a) - ZOOM_REACH * c_r) * dble(n_base_bps) / box_h)
             cnt_b(a) = floor((px(a) + ZOOM_REACH * c_r) * dble(n_base_bps) / box_h) - lo_b(a) + 1
             if (cnt_b(a) > n_base_bps) cnt_b(a) = n_base_bps
          end do
          do q_c = 0, cnt_b(1) * cnt_b(2) * cnt_b(3) - 1
             x_b(1) = modulo(lo_b(1) + modulo(q_c, cnt_b(1)), n_base_bps)
             x_b(2) = modulo(lo_b(2) + modulo(q_c / cnt_b(1), cnt_b(2)), n_base_bps)
             x_b(3) = modulo(lo_b(3) + q_c / (cnt_b(1) * cnt_b(2)), n_base_bps)
             ky = cm_key(x_b(1), x_b(2), x_b(3))
             if (n_s == cap_s) call zoom_grow_clouds(cap_s, n_s, sx, su, sw, sr, skey, sdst)
             n_s = n_s + 1
             sx(:, n_s) = px; su(:, n_s) = pu; sw(n_s) = pw; sr(n_s) = c_r
             skey(n_s) = ky; sdst(n_s) = owner_of(M%lev(M%base)%cut, M%nrank, ky)
          end do
       end do

       do lv = M%base, M%top
          call zoom_route_clouds(M, sx, su, sw, sr, skey, sdst, n_s, rx, ru, rw, rr, rkey, n_r)
          deallocate(sx, su, sw, sr, skey, sdst)
          cap_s = 4096; n_s = 0
          allocate(sx(3, cap_s), su(3, cap_s), sw(cap_s), sr(cap_s), skey(cap_s), sdst(cap_s))
          associate(L => M%lev(lv))
            allocate(blk(max(n_r, 1)), first(L%nb + 1), cur(L%nb + 1), ord(max(n_r, 1)))
            first = 0
            do i = 1, n_r
               blk(i) = find_key(L%key, L%nb, rkey(i))
               if (blk(i) > 0) first(blk(i) + 1) = first(blk(i) + 1) + 1
            end do
            first(1) = 1
            do b = 1, L%nb
               first(b + 1) = first(b) + first(b + 1)
            end do
            cur = first
            do i = 1, n_r
               if (blk(i) > 0) then
                  ord(cur(blk(i))) = i
                  cur(blk(i)) = cur(blk(i)) + 1
               end if
            end do
            !$omp parallel do private(i) schedule(dynamic,4) if(L%nb >= 16)
            do b = 1, L%nb
               do i = first(b), first(b + 1) - 1
                  call zoom_add_cloud_to_block(L, b, box_h, full_v, &
                       rx(:, ord(i)), ru(:, ord(i)), rw(ord(i)), rr(ord(i)), g_arr(lv)%a(:,:,:,:,b))
               end do
            end do
            !$omp end parallel do
            if (lv < M%top) then
               do b = 1, L%nb
                  if (L%cv(b) == 0_int64) cycle
                  call cm_key_xyz(L%key(b), bo)
                  do i = first(b), first(b + 1) - 1
                     do e_o = 0, 7
                        is_near = btest(L%cv(b), cm_oct_bit(iand(e_o,1), iand(ishft(e_o,-1),1), ishft(e_o,-2)))
                        do a = 1, 3
                           if (.not. is_near) exit
                           d = (dble(NB * bo(a) + 4 * iand(ishft(e_o, -(a - 1)), 1) + 2)) * L%h - rx(a, ord(i))
                           d = d - box_h * dnint(d / box_h)
                           is_near = (abs(d) < ZOOM_REACH * rr(ord(i)) + 2.0d0 * L%h)
                        end do
                        if (.not. is_near) cycle
                        ky = ior(ishft(L%key(b), 3), int(e_o, int64))
                        if (n_s == cap_s) call zoom_grow_clouds(cap_s, n_s, sx, su, sw, sr, skey, sdst)
                        n_s = n_s + 1
                        sx(:, n_s) = rx(:, ord(i)); su(:, n_s) = ru(:, ord(i))
                        sw(n_s) = rw(ord(i)); sr(n_s) = rr(ord(i))
                        skey(n_s) = ky; sdst(n_s) = owner_of(M%lev(lv + 1)%cut, M%nrank, ky)
                     end do
                  end do
               end do
            end if
            deallocate(blk, first, cur, ord)
          end associate
          deallocate(rx, ru, rw, rr, rkey)
       end do
       deallocate(sx, su, sw, sr, skey, sdst)
       at_i = at_i + ZOOM_CHUNK
    end do
  end subroutine zoom_one_lattice

  subroutine zoom_lattices_on_mesh(M, f_arr)
    type(fine_mesh_t), intent(in) :: M
    type(level_z4_t), intent(inout) :: f_arr(MAX_LEV)
    type(level_z5_t) :: g_arr(MAX_LEV)
    integer :: z, i_from, i_to, lv, b, i, j, k
    real(dp) :: o_wt

    do lv = M%base, M%top
       f_arr(lv)%a = 0.0d0
    end do
    do z = 0, g_zoom_ic%n_lev - 1
       i_from = 1
       do while (i_from <= g_zoom_ic%n_pt)
          if (g_zoom_ic%pt_lev(i_from) == z) exit
          i_from = i_from + 1
       end do
       i_to = i_from
       do while (i_to <= g_zoom_ic%n_pt)
          if (g_zoom_ic%pt_lev(i_to) /= z) exit
          i_to = i_to + 1
       end do
       do lv = M%base, M%top
          allocate(g_arr(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, 5, max(M%lev(lv)%nb, 1)))
          g_arr(lv)%a = 0.0d0
       end do
       call zoom_one_lattice(M, i_from, i_to, g_arr)
       do lv = M%base, M%top
          associate(L => M%lev(lv))
            do b = 1, L%nb
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        if (z == 0) then
                           o_wt = 1.0d0
                        else if (g_arr(lv)%a(i,j,k,1,b) > 0.0d0) then
                           o_wt = g_arr(lv)%a(i,j,k,2,b) / g_arr(lv)%a(i,j,k,1,b)
                        else
                           o_wt = 0.0d0
                        end if
                        if (o_wt /= 0.0d0) then
                           f_arr(lv)%a(i,j,k,1:4,b) = (1.0d0 - o_wt) * f_arr(lv)%a(i,j,k,1:4,b) + &
                                g_arr(lv)%a(i,j,k,2:5,b)
                        end if
                     end do
                  end do
               end do
            end do
          end associate
          deallocate(g_arr(lv)%a)
       end do
    end do
  end subroutine zoom_lattices_on_mesh

  subroutine fdm_zoom_apply_state(dm_share)
    use amr_commons, only: myid
    use fdm_commons, only: hbar_code, fdm_turns, fdm_norm_init, fdm_remesh_loss
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    real(dp), intent(in) :: dm_share
    type(level_z4_t) :: f_arr(MAX_LEV)
    type(level_cell_t) :: div_c(MAX_LEV), v_c(MAX_LEV)
    type(level_pad_t) :: u_p(MAX_LEV), s_p(MAX_LEV)
    real(dp) :: least_loc, least_glob, mean2(2), target_m, now_m, top_j, h_lv
    integer :: lv, b, i, j, k, a, rc, info

    call fdm_fine_rebuild_from_ramses(.true., .true.)
    g_mesh%mean_mass = dm_share
    fdm_norm_init = dm_share
    do lv = 1, MAX_LEV
       if (allocated(g_zoom_ic%zoom_speed(lv)%a)) deallocate(g_zoom_ic%zoom_speed(lv)%a)
    end do
    do lv = g_mesh%base, g_mesh%top
       allocate(f_arr(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, 4, max(g_mesh%lev(lv)%nb, 1)))
       allocate(g_zoom_ic%zoom_speed(lv)%a(0:NB-1, 0:NB-1, 0:NB-1, max(g_mesh%lev(lv)%nb, 1)))
    end do
    g_zoom_ic%have_speed = .true.
    call zoom_lattices_on_mesh(g_mesh, f_arr)

    least_loc = 1.0d300
    do lv = g_mesh%base, g_mesh%top
       associate(L => g_mesh%lev(lv))
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     top_j = max(abs(f_arr(lv)%a(i,j,k,2,b)), abs(f_arr(lv)%a(i,j,k,3,b)), &
                          abs(f_arr(lv)%a(i,j,k,4,b)))
                     g_zoom_ic%zoom_speed(lv)%a(i,j,k,b) = top_j / max(f_arr(lv)%a(i,j,k,1,b), 1.0d-300)
                     least_loc = min(least_loc, f_arr(lv)%a(i,j,k,1,b))
                     L%psi_re(i,j,k,b) = sqrt(dm_share * max(f_arr(lv)%a(i,j,k,1,b), 0.0d0))
                  end do
               end do
            end do
         end do
       end associate
    end do
    least_glob = least_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(least_loc, least_glob, 1, MPI_DOUBLE_PRECISION, MPI_MIN, g_mesh%comm, info)
#endif
    if (least_glob <= 0.0d0) then
       if (myid == 1) write(*,'(A,ES12.4)') &
            'ERROR: zoom IC density falls to ', least_glob, ' (too evolved for single wave; start earlier)'
       call clean_stop
    end if

    call alloc_level_cell_range(g_mesh, g_mesh%base, g_mesh%top, div_c)
    call alloc_level_cell_range(g_mesh, g_mesh%base, g_mesh%top, v_c)
    call alloc_level_pad_range(g_mesh, g_mesh%base, g_mesh%top, u_p)
    call alloc_level_pad_range(g_mesh, g_mesh%base, g_mesh%top, s_p)

    do a = 1, 3
       do lv = g_mesh%base, g_mesh%top
          associate(L => g_mesh%lev(lv))
            do b = 1, L%nb
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        u_p(lv)%a(i,j,k,b) = f_arr(lv)%a(i,j,k,a+1,b) / f_arr(lv)%a(i,j,k,1,b)
                        v_c(lv)%a(i,j,k,b) = u_p(lv)%a(i,j,k,b)
                     end do
                  end do
               end do
            end do
          end associate
          if (lv > g_mesh%base) then
             call cm_fill_centre(g_mesh, lv, u_p(lv)%a, u_p(lv - 1)%a, CM_A2)
          else
             call cm_fill_centre(g_mesh, lv, u_p(lv)%a, mode=CM_A2)
          end if
       end do
       if (.not. g_mesh%started) then
          call mesh_integrals_cell(g_mesh, v_c, .false., mean2)
          g_mesh%turns(a) = floor(mean2(1) * g_mesh%boxlen_eff / (TWOPI_DP * hbar_code) + 0.5d0)
          fdm_turns(a) = g_mesh%turns(a)
       end if
       do lv = g_mesh%base, g_mesh%top
          associate(L => g_mesh%lev(lv))
            h_lv = L%h
            do b = 1, L%nb
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        if (a == 1) then
                           div_c(lv)%a(i,j,k,b) = div_c(lv)%a(i,j,k,b) + &
                                (8.0d0*(u_p(lv)%a(i+1,j,k,b)-u_p(lv)%a(i-1,j,k,b)) - &
                                 u_p(lv)%a(i+2,j,k,b) + u_p(lv)%a(i-2,j,k,b)) / (12.0d0 * h_lv)
                        else if (a == 2) then
                           div_c(lv)%a(i,j,k,b) = div_c(lv)%a(i,j,k,b) + &
                                (8.0d0*(u_p(lv)%a(i,j+1,k,b)-u_p(lv)%a(i,j-1,k,b)) - &
                                 u_p(lv)%a(i,j+2,k,b) + u_p(lv)%a(i,j-2,k,b)) / (12.0d0 * h_lv)
                        else
                           div_c(lv)%a(i,j,k,b) = div_c(lv)%a(i,j,k,b) + &
                                (8.0d0*(u_p(lv)%a(i,j,k+1,b)-u_p(lv)%a(i,j,k-1,b)) - &
                                 u_p(lv)%a(i,j,k+2,b) + u_p(lv)%a(i,j,k-2,b)) / (12.0d0 * h_lv)
                        end if
                     end do
                  end do
               end do
            end do
          end associate
       end do
    end do
    g_mesh%started = .true.

    call mesh_solve_l_poisson(g_mesh, div_c, s_p, 'the velocities at the start', rc)
    if (rc /= 0) then
       if (myid == 1) write(*,'(A)') 'ERROR: zoom IC velocity-potential solve failed'
       call clean_stop
    end if
    do lv = g_mesh%base, g_mesh%top
       associate(L => g_mesh%lev(lv))
         L%psi_im = s_p(lv)%a / hbar_code
       end associate
       call from_amplitude_level(g_mesh, lv, hbar_code, 1.0d0)
    end do
    target_m = dm_share * (g_mesh%boxlen_eff**3)
    now_m = mesh_mass(g_mesh)
    if (now_m > 0.0d0) then
       fdm_remesh_loss = abs(now_m / target_m - 1.0d0)
       call scale_all_field(g_mesh, sqrt(target_m / now_m))
    end if
    call fdm_fine_sync_to_ramses(.true.)

    do lv = g_mesh%base, g_mesh%top
       deallocate(f_arr(lv)%a)
    end do
    call free_level_cell_range(g_mesh%base, g_mesh%top, div_c)
    call free_level_cell_range(g_mesh%base, g_mesh%top, v_c)
    call free_level_pad_range(g_mesh%base, g_mesh%top, u_p)
    call free_level_pad_range(g_mesh%base, g_mesh%top, s_p)
  end subroutine fdm_zoom_apply_state

  subroutine fdm_zoom_check_speed()
    use amr_commons, only: myid, fdm_fluid_levels
    use fdm_commons, only: hbar_code
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer :: lv, b, i, j, k, more, info
    real(dp) :: vol, turn_v, u_v, s_loc(2), s_glob(2), top_l, top_g

    if (.not. g_zoom_ic%have_speed) return
    s_loc = 0.0d0; top_l = 0.0d0
    do lv = g_mesh%base, g_mesh%top
       if (lv < g_mesh%first_wave) cycle
       associate(L => g_mesh%lev(lv))
         vol = L%h**3
         turn_v = (TWOPI_DP / 3.0d0) * hbar_code / L%h
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                     u_v = g_zoom_ic%zoom_speed(lv)%a(i,j,k,b)
                     s_loc(1) = s_loc(1) + vol
                     top_l = max(top_l, u_v / turn_v)
                     if (u_v > turn_v) s_loc(2) = s_loc(2) + vol
                  end do
               end do
            end do
         end do
       end associate
    end do
    s_glob = s_loc; top_g = top_l
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(s_loc, s_glob, 2, MPI_DOUBLE_PRECISION, MPI_SUM, g_mesh%comm, info)
    call MPI_ALLREDUCE(top_l, top_g, 1, MPI_DOUBLE_PRECISION, MPI_MAX, g_mesh%comm, info)
#endif
    if (s_glob(2) > 0.01d0 * s_glob(1)) then
       more = ceiling(log(max(top_g, 1.0d0)) / log(2.0d0) - 1.0d-9)
       if (myid == 1) then
          write(*,'(A,F6.2,A,F6.2,A,I0,A,I0)') &
               'ERROR: zoom IC velocity exceeds 2*pi/3 rad/cell in ', &
               100.0d0 * s_glob(2) / max(s_glob(1), 1.0d-300), &
               '% of wave volume (up to ', top_g, 'x limit); set fdm_fluid_levels >= ', &
               fdm_fluid_levels + more, ' and levelmax >= ', g_mesh%base + fdm_fluid_levels + more
       end if
       call clean_stop
    end if
  end subroutine fdm_zoom_check_speed

  ! ================================================================
  ! Opt-in Nuclear Multi-Patch Complex IC Loader (FDM_NUCLEAR_IC_V1)
  ! ================================================================
  logical function fdm_nuclear_is_active() result(yes)
    yes = g_nuc_ic%active
  end function fdm_nuclear_is_active

  subroutine fdm_nuclear_free_ic()
    integer :: ip
    if (allocated(g_nuc_ic%p)) then
       do ip = 1, size(g_nuc_ic%p)
          if (allocated(g_nuc_ic%p(ip)%re)) deallocate(g_nuc_ic%p(ip)%re)
          if (allocated(g_nuc_ic%p(ip)%im)) deallocate(g_nuc_ic%p(ip)%im)
       end do
       deallocate(g_nuc_ic%p)
    end if
    g_nuc_ic%active = .false.
    g_nuc_ic%n_patches = 0
    g_nuc_ic%boxlen_file = 0.0d0
  end subroutine fdm_nuclear_free_ic

  subroutine fdm_nuclear_load_ic(filename)
    use amr_commons, only: myid, boxlen, icoarse_min, icoarse_max
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    character(len=*), intent(in) :: filename
    integer :: ilun, ios, ip, n_p, dims(3), info, err_i
    real(dp) :: box_eff, box_f, hdr_d(4)
    character(len=16) :: magic
    logical :: ex

    call fdm_nuclear_free_ic()
    box_eff = boxlen / dble(icoarse_max - icoarse_min + 1)
    err_i = 0; n_p = 0; box_f = 0.0d0

    if (myid == 1) then
       inquire(file=trim(filename), exist=ex)
       if (.not. ex) then
          write(*,'(A,A)') 'ERROR: missing fdm_nuclear_ic_file: ', trim(filename)
          err_i = 1
       else
          ilun = 96
          open(unit=ilun, file=trim(filename), form='unformatted', access='stream', status='old', action='read', iostat=ios)
          if (ios /= 0) then
             write(*,'(A,A,A,I0)') 'ERROR: cannot open fdm_nuclear_ic_file ', trim(filename), ' iostat=', ios
             err_i = 1
          else
             read(ilun, iostat=ios) magic
             read(ilun, iostat=ios) n_p
             read(ilun, iostat=ios) box_f
             if (ios /= 0 .or. magic(1:15) /= 'FDM_NUCLEAR_IC1' .or. n_p <= 0 .or. n_p > 32) then
                write(*,'(A,A)') 'ERROR: invalid FDM_NUCLEAR_IC1 header in ', trim(filename)
                err_i = 1
             else if (abs(box_f / box_eff - 1.0d0) > 1.0d-9) then
                write(*,'(A,ES18.10,A,ES18.10)') 'ERROR: fdm_nuclear_ic_file boxlen mismatch: file=', &
                     box_f, ' namelist=', box_eff
                err_i = 1
             else
                allocate(g_nuc_ic%p(n_p))
                do ip = 1, n_p
                   read(ilun, iostat=ios) dims(1:3)
                   read(ilun, iostat=ios) hdr_d(1:4)
                   if (ios /= 0 .or. any(dims <= 0) .or. hdr_d(4) <= 0.0d0) then
                      write(*,'(A,I0)') 'ERROR: invalid patch header in fdm_nuclear_ic_file patch=', ip
                      err_i = 1
                      exit
                   end if
                   g_nuc_ic%p(ip)%nx = dims(1)
                   g_nuc_ic%p(ip)%ny = dims(2)
                   g_nuc_ic%p(ip)%nz = dims(3)
                   g_nuc_ic%p(ip)%x0 = hdr_d(1:3)
                   g_nuc_ic%p(ip)%dx = hdr_d(4)
                   allocate(g_nuc_ic%p(ip)%re(dims(1), dims(2), dims(3)))
                   allocate(g_nuc_ic%p(ip)%im(dims(1), dims(2), dims(3)))
                   read(ilun, iostat=ios) g_nuc_ic%p(ip)%re
                   if (ios == 0) read(ilun, iostat=ios) g_nuc_ic%p(ip)%im
                   if (ios /= 0) then
                      write(*,'(A,I0)') 'ERROR: truncated patch data in fdm_nuclear_ic_file patch=', ip
                      err_i = 1
                      exit
                   end if
                end do
             end if
             close(ilun)
          end if
       end if
    end if
#ifndef WITHOUTMPI
    call MPI_BCAST(err_i, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
    if (err_i /= 0) call clean_stop
    call MPI_BCAST(n_p, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
    call MPI_BCAST(box_f, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
    if (myid /= 1) allocate(g_nuc_ic%p(n_p))
    do ip = 1, n_p
       if (myid == 1) then
          dims = [g_nuc_ic%p(ip)%nx, g_nuc_ic%p(ip)%ny, g_nuc_ic%p(ip)%nz]
          hdr_d(1:3) = g_nuc_ic%p(ip)%x0
          hdr_d(4) = g_nuc_ic%p(ip)%dx
       end if
       call MPI_BCAST(dims, 3, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
       call MPI_BCAST(hdr_d, 4, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
       if (myid /= 1) then
          g_nuc_ic%p(ip)%nx = dims(1)
          g_nuc_ic%p(ip)%ny = dims(2)
          g_nuc_ic%p(ip)%nz = dims(3)
          g_nuc_ic%p(ip)%x0 = hdr_d(1:3)
          g_nuc_ic%p(ip)%dx = hdr_d(4)
          allocate(g_nuc_ic%p(ip)%re(dims(1), dims(2), dims(3)))
          allocate(g_nuc_ic%p(ip)%im(dims(1), dims(2), dims(3)))
       end if
       call MPI_BCAST(g_nuc_ic%p(ip)%re, dims(1)*dims(2)*dims(3), MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
       call MPI_BCAST(g_nuc_ic%p(ip)%im, dims(1)*dims(2)*dims(3), MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
    end do
#else
    if (err_i /= 0) call clean_stop
#endif
    g_nuc_ic%n_patches = n_p
    g_nuc_ic%boxlen_file = box_f
    g_nuc_ic%active = .true.
    if (myid == 1) then
       write(*,'(A,A,A,I0,A,ES12.5)') ' FDM nuclear IC loaded: ', trim(filename), &
            ' patches=', n_p, ' boxlen=', box_f
    end if
  end subroutine fdm_nuclear_load_ic

  pure subroutine eval_nuclear_ic(x_pos, re_out, im_out)
    real(dp), intent(in) :: x_pos(3)
    real(dp), intent(out) :: re_out, im_out
    integer :: ip, i0, j0, k0, i1, j1, k1, nx_p, ny_p, nz_p
    real(dp) :: fx, fy, fz, tx, ty, tz, xw(3), dx_p
    real(dp) :: c000, c100, c010, c110, c001, c101, c011, c111

    xw = modulo(x_pos, g_nuc_ic%boxlen_file)
    do ip = g_nuc_ic%n_patches, 1, -1
       nx_p = g_nuc_ic%p(ip)%nx
       ny_p = g_nuc_ic%p(ip)%ny
       nz_p = g_nuc_ic%p(ip)%nz
       dx_p = g_nuc_ic%p(ip)%dx
       fx = (xw(1) - g_nuc_ic%p(ip)%x0(1)) / dx_p - 0.5d0
       fy = (xw(2) - g_nuc_ic%p(ip)%x0(2)) / dx_p - 0.5d0
       fz = (xw(3) - g_nuc_ic%p(ip)%x0(3)) / dx_p - 0.5d0
       if (ip > 1) then
          if (fx < 1.0d0 .or. fx > dble(nx_p) - 2.0d0) cycle
          if (fy < 1.0d0 .or. fy > dble(ny_p) - 2.0d0) cycle
          if (fz < 1.0d0 .or. fz > dble(nz_p) - 2.0d0) cycle
          i0 = floor(fx); j0 = floor(fy); k0 = floor(fz)
          tx = fx - dble(i0); ty = fy - dble(j0); tz = fz - dble(k0)
          i0 = i0 + 1; j0 = j0 + 1; k0 = k0 + 1
          i1 = i0 + 1; j1 = j0 + 1; k1 = k0 + 1
       else
          i0 = floor(fx); j0 = floor(fy); k0 = floor(fz)
          tx = fx - dble(i0); ty = fy - dble(j0); tz = fz - dble(k0)
          i0 = modulo(i0, nx_p) + 1; i1 = modulo(i0, nx_p) + 1
          j0 = modulo(j0, ny_p) + 1; j1 = modulo(j0, ny_p) + 1
          k0 = modulo(k0, nz_p) + 1; k1 = modulo(k0, nz_p) + 1
       end if
       c000 = g_nuc_ic%p(ip)%re(i0,j0,k0); c100 = g_nuc_ic%p(ip)%re(i1,j0,k0)
       c010 = g_nuc_ic%p(ip)%re(i0,j1,k0); c110 = g_nuc_ic%p(ip)%re(i1,j1,k0)
       c001 = g_nuc_ic%p(ip)%re(i0,j0,k1); c101 = g_nuc_ic%p(ip)%re(i1,j0,k1)
       c011 = g_nuc_ic%p(ip)%re(i0,j1,k1); c111 = g_nuc_ic%p(ip)%re(i1,j1,k1)
       re_out = ((c000*(1.0d0-tx) + c100*tx)*(1.0d0-ty) + (c010*(1.0d0-tx) + c110*tx)*ty)*(1.0d0-tz) + &
                ((c001*(1.0d0-tx) + c101*tx)*(1.0d0-ty) + (c011*(1.0d0-tx) + c111*tx)*ty)*tz
       c000 = g_nuc_ic%p(ip)%im(i0,j0,k0); c100 = g_nuc_ic%p(ip)%im(i1,j0,k0)
       c010 = g_nuc_ic%p(ip)%im(i0,j1,k0); c110 = g_nuc_ic%p(ip)%im(i1,j1,k0)
       c001 = g_nuc_ic%p(ip)%im(i0,j0,k1); c101 = g_nuc_ic%p(ip)%im(i1,j0,k1)
       c011 = g_nuc_ic%p(ip)%im(i0,j1,k1); c111 = g_nuc_ic%p(ip)%im(i1,j1,k1)
       im_out = ((c000*(1.0d0-tx) + c100*tx)*(1.0d0-ty) + (c010*(1.0d0-tx) + c110*tx)*ty)*(1.0d0-tz) + &
                ((c001*(1.0d0-tx) + c101*tx)*(1.0d0-ty) + (c011*(1.0d0-tx) + c111*tx)*ty)*tz
       return
    end do
    re_out = 0.0d0; im_out = 0.0d0
  end subroutine eval_nuclear_ic

  subroutine fdm_nuclear_apply_to_ramses()
    use amr_commons, only: myid, levelmin, nlevelmax, headl, next, son, xg, &
         icoarse_min, jcoarse_min, kcoarse_min, icoarse_max, boxlen, ncoarse, amr_block_size
    use poisson_commons, only: psi_re, psi_im
    use fdm_commons, only: fdm_norm_init, fdm_turns
#include "amr_index.h"
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer :: lv, ind, igrid, icell, ix, iy, iz, info
    real(dp) :: dx, box_eff, skip_loc(3), xc(twotondim, 3), xcell(3), pr, pi_v, mass_loc, mass_glob

    if (.not. g_nuc_ic%active) return
    fdm_turns = 0
    box_eff = boxlen / dble(icoarse_max - icoarse_min + 1)
    skip_loc = [dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)]
    mass_loc = 0.0d0
    do lv = levelmin, nlevelmax
       dx = 0.5d0**lv
       do ind = 1, twotondim
          iz = (ind - 1) / 4
          iy = (ind - 1 - 4 * iz) / 2
          ix = ind - 1 - 2 * iy - 4 * iz
          xc(ind, 1) = (dble(ix) - 0.5d0) * dx
          xc(ind, 2) = (dble(iy) - 0.5d0) * dx
          xc(ind, 3) = (dble(iz) - 0.5d0) * dx
       end do
       do ind = 1, twotondim
          igrid = headl(myid, lv)
          do while (igrid > 0)
             icell = ICELL_OF(igrid, ind)
             if (son(icell) == 0) then
                xcell(1:3) = (xg(igrid, 1:3) + xc(ind, 1:3) - skip_loc(1:3)) * box_eff
                call eval_nuclear_ic(xcell, pr, pi_v)
                psi_re(icell) = pr
                psi_im(icell) = pi_v
                mass_loc = mass_loc + (pr * pr + pi_v * pi_v) * (dx * box_eff)**3
             end if
             igrid = next(igrid)
          end do
       end do
    end do
    mass_glob = mass_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(mass_loc, mass_glob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#endif
    fdm_norm_init = mass_glob / (box_eff**3)
    do lv = levelmin, nlevelmax
       call make_virtual_fine_dp(psi_re(1), lv)
       call make_virtual_fine_dp(psi_im(1), lv)
    end do
    if (myid == 1) write(*,'(A,ES20.12)') ' FDM nuclear IC applied: M_tot=', mass_glob
  end subroutine fdm_nuclear_apply_to_ramses

  ! ================================================================
  ! Time-Synchronized Binary & Wave Ledger (fdm_sink_ledger.csv)
  ! ================================================================
  subroutine fdm_write_sink_ledger_row(dt_row, g_wave_only, npts_w, t_override)
    use amr_commons, only: myid, nstep_coarse, nrestart, t, aexp, cosmo, omega_m, sink, &
         icoarse_min, jcoarse_min, kcoarse_min, fdm_ledger_r, fdm_nrefine_dB
    use amr_parameters, only: fdm_bh_ramp_time, fdm_ext_wall_v, fdm_ext_wall_rin, fdm_ext_wall_rout
    use pm_commons, only: nsink, xsink, vsink, msink
    use fdm_commons, only: hbar_code, fdm_remesh_loss
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    real(dp), intent(in) :: dt_row
    real(dp), intent(in), optional :: g_wave_only(3, *)
    integer, intent(in), optional :: npts_w
    real(dp), intent(in), optional :: t_override

    type(level_pad_t) :: xre(MAX_LEV), xim(MAX_LEV)
    integer :: lv, b, i, j, k, ks, d_i, xyz(3), info, ilun, ios, nw, step_w
    real(dp) :: mass_w, kin_w, pot_w, rho_max_w, fast_w, t_val, bohr_c, bohr_single, factG, heavy, m_tot_bh
    real(dp) :: skip_l(3), x_ctr(3), m_sum, dx_s(3), xw(3), dv(3), r_dist, vol, wv, rho_v
    real(dp) :: gre(3), gim(3), inv2h, g2, espec, map_loc(9), map_glob(9), ekin_bh, s_row
    real(dp) :: jvec(3), jr_val, v_ext_c, dr_shell
    real(dp) :: phi_ref_loc(2), phi_ref_glob(2), phi_ref, m_eff_ref
    real(dp) :: x1(3), x2(3), v1(3), v2(3), gw1(3), gw2(3), m1, m2
    logical :: ex

    if (.not. g_mesh%initialized) return
    call mesh_totals(g_mesh, hbar_code, fdm_nrefine_dB, mass_w, kin_w, pot_w, rho_max_w, fast_w)
    skip_l = [dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)] * g_mesh%boxlen_eff
    t_val = t
    if (present(t_override)) t_val = t_override
    if (cosmo) then
       factG = (3.0d0 / (8.0d0 * PI_DP)) * omega_m * aexp
       s_row = 1.0d0
    else
       factG = 1.0d0
       s_row = bh_ramp_factor(t_val, fdm_bh_ramp_time)
    end if

    x1 = 0.0d0; x2 = 0.0d0; v1 = 0.0d0; v2 = 0.0d0
    gw1 = 0.0d0; gw2 = 0.0d0; m1 = 0.0d0; m2 = 0.0d0
    bohr_c = 0.0d0; bohr_single = 0.0d0; ekin_bh = 0.0d0; m_tot_bh = 0.0d0
    nw = 0
    if (present(npts_w)) nw = npts_w

    if (sink .and. nsink > 0) then
       x1 = xsink(1, 1:3) - skip_l; v1 = vsink(1, 1:3); m1 = msink(1)
       if (present(g_wave_only) .and. nw >= 1) gw1 = g_wave_only(1:3, 1)
       if (nsink >= 2) then
          x2 = xsink(2, 1:3) - skip_l; v2 = vsink(2, 1:3); m2 = msink(2)
          if (present(g_wave_only) .and. nw >= 2) gw2 = g_wave_only(1:3, 2)
       end if
       x_ctr = x1
       m_sum = m1
       dx_s = 0.0d0
       ekin_bh = 0.5d0 * msink(1) * sum(vsink(1, 1:3)**2)
       do ks = 2, nsink
          do d_i = 1, 3
             dx_s(d_i) = dx_s(d_i) + msink(ks) * (xsink(ks, d_i) - xsink(1, d_i) - &
                  g_mesh%boxlen_eff * dnint((xsink(ks, d_i) - xsink(1, d_i)) / g_mesh%boxlen_eff))
          end do
          m_sum = m_sum + msink(ks)
          ekin_bh = ekin_bh + 0.5d0 * msink(ks) * sum(vsink(ks, 1:3)**2)
       end do
       m_tot_bh = m_sum
       do d_i = 1, 3
          x_ctr(d_i) = modulo(x_ctr(d_i) + dx_s(d_i) / max(m_sum, 1.0d-300), g_mesh%boxlen_eff)
       end do
       heavy = maxval(msink(1:nsink))
       if (heavy > 0.0d0 .and. g_mesh%lev(g_mesh%top)%h > 0.0d0) then
          bohr_single = (hbar_code * hbar_code / max(factG * heavy, 1.0d-300)) / g_mesh%lev(g_mesh%top)%h
          bohr_c = (hbar_code * hbar_code / max(factG * m_tot_bh, 1.0d-300)) / g_mesh%lev(g_mesh%top)%h
       end if
    else
       x_ctr = 0.5d0 * g_mesh%boxlen_eff
    end if

    call alloc_level_pad(g_mesh, xre)
    call alloc_level_pad(g_mesh, xim)
    do lv = g_mesh%base, g_mesh%top
       do b = 1, g_mesh%lev(lv)%nb
          xre(lv)%a(0:NB-1,0:NB-1,0:NB-1,b) = g_mesh%lev(lv)%psi_re(0:NB-1,0:NB-1,0:NB-1,b)
          xim(lv)%a(0:NB-1,0:NB-1,0:NB-1,b) = g_mesh%lev(lv)%psi_im(0:NB-1,0:NB-1,0:NB-1,b)
       end do
    end do
    if (g_mesh%top >= g_mesh%first_wave) then
       call fill_around_range(g_mesh, g_mesh%first_wave, xre)
       call fill_around_range(g_mesh, g_mesh%first_wave, xim)
    end if

    ! Zero-point potential gauge offset at outer box boundary (Phi_iso -> 0 as r -> inf)
    m_eff_ref = mass_w + s_row * m_tot_bh
    phi_ref_loc = 0.0d0
    if (.not. cosmo) then
       associate(BL => g_mesh%lev(g_mesh%base))
         do b = 1, BL%nb
            call cm_key_xyz(BL%key(b), xyz)
            do k = 0, NB - 1
               xw(3) = (dble(NB * xyz(3) + k) + 0.5d0) * BL%h
               dv(3) = xw(3) - x_ctr(3)
               dv(3) = dv(3) - g_mesh%boxlen_eff * dnint(dv(3) / g_mesh%boxlen_eff)
               do j = 0, NB - 1
                  xw(2) = (dble(NB * xyz(2) + j) + 0.5d0) * BL%h
                  dv(2) = xw(2) - x_ctr(2)
                  dv(2) = dv(2) - g_mesh%boxlen_eff * dnint(dv(2) / g_mesh%boxlen_eff)
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(BL%cv(b), i, j, k)) cycle
                     xw(1) = (dble(NB * xyz(1) + i) + 0.5d0) * BL%h
                     dv(1) = xw(1) - x_ctr(1)
                     dv(1) = dv(1) - g_mesh%boxlen_eff * dnint(dv(1) / g_mesh%boxlen_eff)
                     if (max(abs(dv(1)), abs(dv(2)), abs(dv(3))) > 0.45d0 * g_mesh%boxlen_eff) then
                        r_dist = sqrt(dv(1)*dv(1) + dv(2)*dv(2) + dv(3)*dv(3))
                        phi_ref_loc(1) = phi_ref_loc(1) + (BL%phi(i,j,k,b) + factG * m_eff_ref / max(r_dist, 1.0d-30))
                        phi_ref_loc(2) = phi_ref_loc(2) + 1.0d0
                     end if
                  end do
               end do
            end do
         end do
       end associate
    end if
    phi_ref_glob = phi_ref_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(phi_ref_loc, phi_ref_glob, 2, MPI_DOUBLE_PRECISION, MPI_SUM, g_mesh%comm, info)
#endif
    phi_ref = 0.0d0
    if (phi_ref_glob(2) > 0.0d0) phi_ref = phi_ref_glob(1) / phi_ref_glob(2)

    map_loc = 0.0d0
    do lv = g_mesh%base, g_mesh%top
       associate(L => g_mesh%lev(lv))
         vol = L%h**3
         inv2h = 0.5d0 / L%h
         do b = 1, L%nb
            call cm_key_xyz(L%key(b), xyz)
            do k = 0, NB - 1
               xw(3) = (dble(NB * xyz(3) + k) + 0.5d0) * L%h
               dv(3) = xw(3) - x_ctr(3)
               dv(3) = dv(3) - g_mesh%boxlen_eff * dnint(dv(3) / g_mesh%boxlen_eff)
               do j = 0, NB - 1
                  xw(2) = (dble(NB * xyz(2) + j) + 0.5d0) * L%h
                  dv(2) = xw(2) - x_ctr(2)
                  dv(2) = dv(2) - g_mesh%boxlen_eff * dnint(dv(2) / g_mesh%boxlen_eff)
                  do i = 0, NB - 1
                     if (.not. is_leaf_cell(L%cv(b), i, j, k)) cycle
                     xw(1) = (dble(NB * xyz(1) + i) + 0.5d0) * L%h
                     dv(1) = xw(1) - x_ctr(1)
                     dv(1) = dv(1) - g_mesh%boxlen_eff * dnint(dv(1) / g_mesh%boxlen_eff)
                     r_dist = sqrt(dv(1)*dv(1) + dv(2)*dv(2) + dv(3)*dv(3))
                     v_ext_c = 0.0d0
                     if (.not. cosmo .and. fdm_ext_wall_v > 0.0d0) then
                        v_ext_c = ext_wall_pot_cell(xyz, i, j, k, L%h, g_mesh%boxlen_eff, &
                             fdm_ext_wall_v, fdm_ext_wall_rin, fdm_ext_wall_rout)
                     end if
                     jr_val = 0.0d0
                     if (lv < g_mesh%first_wave) then
                        rho_v = max(L%psi_re(i,j,k,b), 0.0d0)
                        wv = vol * cell_weight(L, b, i, j, k) * rho_v
                     else
                        rho_v = xre(lv)%a(i,j,k,b)**2 + xim(lv)%a(i,j,k,b)**2
                        wv = vol * cell_weight(L, b, i, j, k) * rho_v
                        gre(1) = (xre(lv)%a(i+1,j,k,b) - xre(lv)%a(i-1,j,k,b)) * inv2h
                        gre(2) = (xre(lv)%a(i,j+1,k,b) - xre(lv)%a(i,j-1,k,b)) * inv2h
                        gre(3) = (xre(lv)%a(i,j,k+1,b) - xre(lv)%a(i,j,k-1,b)) * inv2h
                        gim(1) = (xim(lv)%a(i+1,j,k,b) - xim(lv)%a(i-1,j,k,b)) * inv2h
                        gim(2) = (xim(lv)%a(i,j+1,k,b) - xim(lv)%a(i,j-1,k,b)) * inv2h
                        gim(3) = (xim(lv)%a(i,j,k+1,b) - xim(lv)%a(i,j,k-1,b)) * inv2h
                        jvec(1) = xre(lv)%a(i,j,k,b)*gim(1) - xim(lv)%a(i,j,k,b)*gre(1)
                        jvec(2) = xre(lv)%a(i,j,k,b)*gim(2) - xim(lv)%a(i,j,k,b)*gre(2)
                        jvec(3) = xre(lv)%a(i,j,k,b)*gim(3) - xim(lv)%a(i,j,k,b)*gre(3)
                        g2 = jvec(1)*jvec(1) + jvec(2)*jvec(2) + jvec(3)*jvec(3)
                        jr_val = hbar_code * (jvec(1)*dv(1) + jvec(2)*dv(2) + jvec(3)*dv(3)) / max(r_dist, 1.0d-30)
                        if (rho_v > 1.0d-30) then
                           espec = 0.5d0 * hbar_code * hbar_code * g2 / (rho_v * rho_v) + (L%phi(i,j,k,b) - phi_ref)
                           if (espec > 0.0d0) map_loc(4) = map_loc(4) + wv
                           if ((espec + v_ext_c) > 0.0d0 .and. jr_val > 0.0d0 .and. r_dist > max(fdm_ledger_r(1), 0.0d0)) then
                              map_loc(8) = map_loc(8) + wv
                           end if
                        end if
                     end if
                     map_loc(9) = map_loc(9) + wv * v_ext_c
                     do d_i = 1, 3
                        if (fdm_ledger_r(d_i) > 0.0d0) then
                           if (r_dist <= fdm_ledger_r(d_i)) map_loc(d_i) = map_loc(d_i) + wv
                           dr_shell = max(1.5d0 * L%h, 0.08d0 * fdm_ledger_r(d_i))
                           if (abs(r_dist - fdm_ledger_r(d_i)) <= dr_shell) then
                              map_loc(4 + d_i) = map_loc(4 + d_i) + (vol * cell_weight(L, b, i, j, k) * jr_val) / (2.0d0 * dr_shell)
                           end if
                        end if
                     end do
                  end do
               end do
            end do
         end do
       end associate
    end do
    map_glob = map_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(map_loc, map_glob, 9, MPI_DOUBLE_PRECISION, MPI_SUM, g_mesh%comm, info)
#endif
    call free_level_pad(g_mesh, xre)
    call free_level_pad(g_mesh, xim)

    if (myid /= 1) return
    step_w = nstep_coarse
    if (present(t_override)) step_w = 0

    ilun = 97
    if (.not. g_ledger_header_done) then
       inquire(file='fdm_sink_ledger.csv', exist=ex)
       if (nrestart > 0 .and. ex) then
          open(unit=ilun, file='fdm_sink_ledger.csv', status='old', position='append', &
               form='formatted', action='write', iostat=ios)
       else
          open(unit=ilun, file='fdm_sink_ledger.csv', status='replace', &
               form='formatted', action='write', iostat=ios)
          if (ios == 0) then
             write(ilun,'(A)') 'step,t_code,aexp,dt_code,x1,y1,z1,vx1,vy1,vz1,'// &
                  'x2,y2,z2,vx2,vy2,vz2,gwx1,gwy1,gwz1,gwx2,gwy2,gwz2,'// &
                  'm1,m2,M_wave,E_kin_wave,E_pot_wave,rho_max,M_ap1,M_ap2,M_ap3,'// &
                  'M_unbound_wave,top_lv,bohr_cells,E_pot_ww,E_pot_bhw,E_kin_bh,'// &
                  'E_pot_bhbh,W_ramp,s_ramp,fast_share,remesh_loss,bohr_cells_single,'// &
                  'F_ap1,F_ap2,F_ap3,M_esc_out,E_ext_wall'
          end if
       end if
       g_ledger_header_done = .true.
    else
       open(unit=ilun, file='fdm_sink_ledger.csv', status='old', position='append', &
            form='formatted', action='write', iostat=ios)
    end if
    if (ios /= 0) then
       write(*,'(A,I0)') 'WARNING: cannot open fdm_sink_ledger.csv, iostat=', ios
       return
    end if
    write(ilun,'(I0,31(",",ES22.14E3),",",I0,15(",",ES16.8E3))') &
         step_w, t_val, aexp, dt_row, &
         x1(1), x1(2), x1(3), v1(1), v1(2), v1(3), &
         x2(1), x2(2), x2(3), v2(1), v2(2), v2(3), &
         gw1(1), gw1(2), gw1(3), gw2(1), gw2(2), gw2(3), &
         m1, m2, mass_w, kin_w, pot_w, rho_max_w, &
         map_glob(1), map_glob(2), map_glob(3), map_glob(4), &
         g_mesh%top, bohr_c, g_epot_ww, g_epot_bhw, ekin_bh, &
         g_epot_bhbh, g_w_ramp, s_row, fast_w, fdm_remesh_loss, bohr_single, &
         map_glob(5), map_glob(6), map_glob(7), map_glob(8), map_glob(9)
    close(ilun)
  end subroutine fdm_write_sink_ledger_row

  ! ================================================================
  ! Standalone exact test harness API (used by tests/test_fdm_fine_wave_exact.f90)
  ! ================================================================
  pure function test_patch_has(n_base, n_fine_lev, shape, lv_rel, x) result(has)
    integer, intent(in) :: n_base, n_fine_lev, shape, lv_rel
    real(dp), intent(in) :: x(3)
    logical :: has
    real(dp) :: half, cut
    integer :: d
    if (lv_rel <= 0) then; has = .true.; return; end if
    if (lv_rel > n_fine_lev) then; has = .false.; return; end if
    half = 0.5d0 / dble(2**lv_rel)
    cut = 0.5d0 - 4.0d0 / dble(n_base) * (1.0d0 - 2.0d0 / dble(2**lv_rel))
    do d = 1, 3
       if (abs(x(d) - 0.5d0) > half) then; has = .false.; return; end if
    end do
    has = .not. (shape == 1 .and. x(1) > cut .and. x(2) > cut)
  end function test_patch_has

  subroutine fdm_fine_test_build_patch(comm, n_base, n_fine_lev, shape, box_len)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer, intent(in) :: comm, n_base, n_fine_lev, shape
    real(dp), intent(in) :: box_len
    integer :: lv_rel, lv, side, bx, by, bz, n_raw, n_glob, n_side, info
    integer(int64), allocatable :: keys(:)
    real(dp) :: mid(3)

    call fdm_fine_free()
    g_mesh%comm = comm
#ifndef WITHOUTMPI
    call MPI_COMM_RANK(comm, g_mesh%me, info)
    call MPI_COMM_SIZE(comm, g_mesh%nrank, info)
#else
    g_mesh%me = 0; g_mesh%nrank = 1
#endif
    g_mesh%base = max(3, nint(log(dble(n_base)) / log(2.0d0)))
    g_mesh%top = g_mesh%base + n_fine_lev
    g_mesh%first_wave = g_mesh%base
    g_mesh%boxlen_eff = box_len
    g_mesh%is_standalone_test = .true.

    do lv_rel = 0, n_fine_lev
       lv = g_mesh%base + lv_rel
       n_side = n_base * (2**lv_rel)
       side = n_side / NB
       allocate(keys(side*side*side))
       n_raw = 0
       do bz = 0, side - 1
          do by = 0, side - 1
             do bx = 0, side - 1
                mid = [(dble(bx)+0.5d0)/dble(side), (dble(by)+0.5d0)/dble(side), (dble(bz)+0.5d0)/dble(side)]
                if (lv_rel > 0 .and. .not. test_patch_has(n_base, n_fine_lev, shape, lv_rel, mid)) cycle
                n_raw = n_raw + 1
                keys(n_raw) = cm_key(bx, by, bz)
             end do
          end do
       end do
       call sort_unique_i64(keys, n_raw, n_glob)
       call build_level_from_glob_keys(g_mesh, lv, keys, n_glob, n_side, box_len)
       deallocate(keys)
    end do
    call finalize_topology(g_mesh)
    if (g_mesh%n_zoom > 0) call zoom_update_bounds(g_mesh)
    g_mesh%initialized = .true.
  end subroutine fdm_fine_test_build_patch

  subroutine fdm_fine_test_set_cell(re_in, im_in, lv_rel, b_idx, i, j, k)
    real(dp), intent(in) :: re_in, im_in
    integer, intent(in) :: lv_rel, b_idx, i, j, k
    g_mesh%lev(g_mesh%base + lv_rel)%psi_re(i, j, k, b_idx) = re_in
    g_mesh%lev(g_mesh%base + lv_rel)%psi_im(i, j, k, b_idx) = im_in
  end subroutine fdm_fine_test_set_cell

  subroutine fdm_fine_test_get_info(lv_rel, nb_out, h_out)
    integer, intent(in) :: lv_rel
    integer, intent(out) :: nb_out
    real(dp), intent(out) :: h_out
    nb_out = g_mesh%lev(g_mesh%base + lv_rel)%nb
    h_out = g_mesh%lev(g_mesh%base + lv_rel)%h
  end subroutine fdm_fine_test_get_info

  subroutine fdm_fine_test_get_cell(lv_rel, b_idx, i, j, k, re_out, im_out, is_lf, x_out, w_out)
    integer, intent(in) :: lv_rel, b_idx, i, j, k
    real(dp), intent(out) :: re_out, im_out, x_out(3), w_out
    logical, intent(out) :: is_lf
    integer :: xyz(3)
    associate(L => g_mesh%lev(g_mesh%base + lv_rel))
      re_out = L%psi_re(i, j, k, b_idx)
      im_out = L%psi_im(i, j, k, b_idx)
      is_lf = is_leaf_cell(L%cv(b_idx), i, j, k)
      call cm_key_xyz(L%key(b_idx), xyz)
      x_out(1) = (dble(NB*xyz(1) + i) + 0.5d0) * L%h
      x_out(2) = (dble(NB*xyz(2) + j) + 0.5d0) * L%h
      x_out(3) = (dble(NB*xyz(3) + k) + 0.5d0) * L%h
      w_out = cell_weight(L, b_idx, i, j, k)
    end associate
  end subroutine fdm_fine_test_get_cell

  subroutine fdm_fine_test_get_phi(lv_rel, b_idx, i, j, k, phi_out)
    integer, intent(in) :: lv_rel, b_idx, i, j, k
    real(dp), intent(out) :: phi_out
    phi_out = g_mesh%lev(g_mesh%base + lv_rel)%phi(i, j, k, b_idx)
  end subroutine fdm_fine_test_get_phi

  subroutine fdm_fine_test_apply_l()
    type(level_pad_t) :: x(MAX_LEV), y(MAX_LEV)
    integer :: lv
    call alloc_level_pad(g_mesh, x)
    call alloc_level_pad(g_mesh, y)
    do lv = g_mesh%base, g_mesh%top
       x(lv)%a = g_mesh%lev(lv)%psi_re
    end do
    call apply_l(g_mesh, x, y)
    do lv = g_mesh%base, g_mesh%top
       g_mesh%lev(lv)%psi_re = y(lv)%a
    end do
    call free_level_pad(g_mesh, x)
    call free_level_pad(M=g_mesh, arr=y)
  end subroutine fdm_fine_test_apply_l

  subroutine fdm_fine_test_drift(hbar, dtau, terms_used)
    real(dp), intent(in) :: hbar, dtau
    integer, intent(out) :: terms_used
    real(dp) :: dummy_loss
    dummy_loss = 0.0d0
    call mesh_drift_dispatch(g_mesh, hbar, dtau, terms_used, dummy_loss)
  end subroutine fdm_fine_test_drift

  subroutine fdm_fine_test_audit(null_d, lin_d, herm_e)
    real(dp), intent(out) :: null_d, lin_d, herm_e
    call mesh_audit(g_mesh, null_d, lin_d, herm_e)
  end subroutine fdm_fine_test_audit

  function fdm_fine_test_mass() result(m)
    real(dp) :: m
    m = mesh_mass(g_mesh)
  end function fdm_fine_test_mass

  subroutine fdm_fine_test_remesh_like(comm, n_base, n_fine_lev, shift_x, box_len, remesh_err)
    integer, intent(in) :: comm, n_base, n_fine_lev
    real(dp), intent(in) :: shift_x, box_len
    real(dp), intent(out) :: remesh_err
    integer :: lv, b, bx, by, bz, side, n_raw, n_glob, n_side, n_fine_l
    integer(int64), allocatable :: keys(:)
    real(dp) :: mid(3), dx, m_before, m_after, fac
    type(block_snap_t) :: snaps(MAX_LEV)

    m_before = mesh_mass(g_mesh)
    do lv = g_mesh%top, g_mesh%base + 1, -1
       call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_re, g_mesh%lev(lv - 1)%psi_re)
       call cm_restrict_centre_pad(g_mesh, lv, g_mesh%lev(lv)%psi_im, g_mesh%lev(lv - 1)%psi_im)
    end do
    do lv = g_mesh%base, g_mesh%top
       associate(L => g_mesh%lev(lv))
         snaps(lv)%nb = L%nb
         allocate(snaps(lv)%key(max(L%nb, 1)))
         allocate(snaps(lv)%re(0:NB-1,0:NB-1,0:NB-1,max(L%nb, 1)))
         allocate(snaps(lv)%im(0:NB-1,0:NB-1,0:NB-1,max(L%nb, 1)))
         if (L%nb > 0) then
            snaps(lv)%key(1:L%nb) = L%key(1:L%nb)
            do b = 1, L%nb
               snaps(lv)%re(:,:,:,b) = L%psi_re(0:NB-1,0:NB-1,0:NB-1,b)
               snaps(lv)%im(:,:,:,b) = L%psi_im(0:NB-1,0:NB-1,0:NB-1,b)
            end do
         end if
       end associate
    end do

    ! Rebuild shifted fine box
    g_mesh%top = g_mesh%base + n_fine_lev
    do lv = g_mesh%base, g_mesh%top
       n_side = n_base * (2**(lv - g_mesh%base))
       side = n_side / NB
       allocate(keys(side*side*side))
       n_raw = 0
       do bz = 0, side - 1
          do by = 0, side - 1
             do bx = 0, side - 1
                mid = [(dble(bx)+0.5d0)/dble(side) - shift_x, (dble(by)+0.5d0)/dble(side) - 0.5d0, (dble(bz)+0.5d0)/dble(side) - 0.5d0]
                mid(1) = mid(1) - dnint(mid(1))
                if (lv > g_mesh%base .and. maxval(abs(mid)) > 0.25d0) cycle
                n_raw = n_raw + 1
                keys(n_raw) = cm_key(bx, by, bz)
             end do
          end do
       end do
       call sort_unique_i64(keys, n_raw, n_glob)
       call build_level_from_glob_keys(g_mesh, lv, keys, n_glob, n_side, box_len)
       deallocate(keys)
    end do
    call finalize_topology(g_mesh)

    call restore_blocks_from_snap(g_mesh, g_mesh%base, snaps(g_mesh%base), &
         g_mesh%lev(g_mesh%base)%psi_re, g_mesh%lev(g_mesh%base)%psi_im)
    do lv = g_mesh%base + 1, g_mesh%top
       call cm_exchange(g_mesh, lv - 1, g_mesh%lev(lv - 1)%psi_re, CM_A2)
       call cm_exchange(g_mesh, lv - 1, g_mesh%lev(lv - 1)%psi_im, CM_A2)
       call cm_interpolate_centre(g_mesh, lv, g_mesh%lev(lv - 1)%psi_re, g_mesh%lev(lv)%psi_re)
       call cm_interpolate_centre(g_mesh, lv, g_mesh%lev(lv - 1)%psi_im, g_mesh%lev(lv)%psi_im)
       call restore_blocks_from_snap(g_mesh, lv, snaps(lv), g_mesh%lev(lv)%psi_re, g_mesh%lev(lv)%psi_im)
    end do
    m_after = mesh_mass(g_mesh)
    remesh_err = abs(m_after / m_before - 1.0d0)
    fac = sqrt(m_before / m_after)
    do lv = g_mesh%base, g_mesh%top
       do b = 1, g_mesh%lev(lv)%nb
          g_mesh%lev(lv)%psi_re(0:NB-1,0:NB-1,0:NB-1,b) = fac * g_mesh%lev(lv)%psi_re(0:NB-1,0:NB-1,0:NB-1,b)
          g_mesh%lev(lv)%psi_im(0:NB-1,0:NB-1,0:NB-1,b) = fac * g_mesh%lev(lv)%psi_im(0:NB-1,0:NB-1,0:NB-1,b)
       end do
       deallocate(snaps(lv)%key, snaps(lv)%re, snaps(lv)%im)
    end do
  end subroutine fdm_fine_test_remesh_like

  subroutine fdm_fine_test_poisson(rc)
    integer, intent(out) :: rc
    type(level_cell_t) :: src_c(MAX_LEV)
    type(level_pad_t) :: phi_p(MAX_LEV)
    integer :: lv
    call alloc_level_cell_range(g_mesh, g_mesh%base, g_mesh%top, src_c)
    call alloc_level_pad_range(g_mesh, g_mesh%base, g_mesh%top, phi_p)
    do lv = g_mesh%base, g_mesh%top
       src_c(lv)%a = g_mesh%lev(lv)%psi_re(0:NB-1, 0:NB-1, 0:NB-1, :)
    end do
    call mesh_solve_l_poisson(g_mesh, src_c, phi_p, 'test', rc)
    do lv = g_mesh%base, g_mesh%top
       g_mesh%lev(lv)%phi = phi_p(lv)%a
       g_mesh%lev(lv)%psi_im = phi_p(lv)%a
    end do
    call free_level_cell_range(g_mesh%base, g_mesh%top, src_c)
    call free_level_pad_range(g_mesh%base, g_mesh%top, phi_p)
  end subroutine fdm_fine_test_poisson

  subroutine fdm_fine_test_point_gravity(fourpi, npts, xpts, mpts, g_on_pts, rc, is_point)
    real(dp), intent(in) :: fourpi
    integer, intent(in) :: npts
    real(dp), intent(in) :: xpts(3, max(npts, 1)), mpts(max(npts, 1))
    real(dp), intent(out) :: g_on_pts(3, max(npts, 1))
    integer, intent(out) :: rc
    logical, intent(in), optional :: is_point
    call compute_composite_forces_core(g_mesh, fourpi, npts, xpts, mpts, g_on_pts, rc, is_point)
  end subroutine fdm_fine_test_point_gravity

  subroutine fdm_fine_test_build_fluid_patch(comm, n_base, n_fine_lev, n_fluid_lev, shape, box_len)
    integer, intent(in) :: comm, n_base, n_fine_lev, n_fluid_lev, shape
    real(dp), intent(in) :: box_len
    call fdm_fine_test_build_patch(comm, n_base, n_fine_lev, shape, box_len)
    g_mesh%first_wave = g_mesh%base + n_fluid_lev
    call find_borders(g_mesh)
  end subroutine fdm_fine_test_build_fluid_patch

  subroutine fdm_fine_test_set_turns(turns_in)
    integer, intent(in) :: turns_in(3)
    g_mesh%turns = turns_in
  end subroutine fdm_fine_test_set_turns

  subroutine fdm_fine_test_set_mean(mean_in)
    real(dp), intent(in) :: mean_in
    g_mesh%mean_mass = mean_in
  end subroutine fdm_fine_test_set_mean

  subroutine fdm_fine_test_fluid_dt(hbar, fourpi, dt_out)
    real(dp), intent(in) :: hbar, fourpi
    real(dp), intent(out) :: dt_out
    dt_out = fluid_dt_max(g_mesh, hbar, fourpi)
  end subroutine fdm_fine_test_fluid_dt

  subroutine fdm_fine_test_fluid_energy(hbar, kin_qp_out, mom_out)
    real(dp), intent(in) :: hbar
    real(dp), intent(out) :: kin_qp_out, mom_out(3)
    call fluid_energy(g_mesh, hbar, kin_qp_out, mom_out)
  end subroutine fdm_fine_test_fluid_energy

  subroutine fdm_fine_test_fluid_too_fast(hbar, fast_out)
    real(dp), intent(in) :: hbar
    real(dp), intent(out) :: fast_out
    integer :: low_f
    real(dp), allocatable :: z_re(:,:,:,:), z_im(:,:,:,:)
    fast_out = 0.0d0
    if (g_mesh%first_wave <= g_mesh%base .or. g_mesh%top < g_mesh%first_wave) return
    low_f = g_mesh%first_wave - 1
    allocate(z_re(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_f)%nb, 1)))
    allocate(z_im(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_f)%nb, 1)))
    call fluid_wave(g_mesh, hbar, z_re, z_im)
    call fluid_covered(g_mesh, z_re, z_im)
    fast_out = fluid_too_fast(g_mesh, hbar, z_re, z_im)
    deallocate(z_re, z_im)
  end subroutine fdm_fine_test_fluid_too_fast

  subroutine fdm_fine_test_totals(hbar, nref, mass_out, kin_out, pot_out, rho_max_out, fast_out)
    real(dp), intent(in) :: hbar
    integer, intent(in) :: nref
    real(dp), intent(out) :: mass_out, kin_out, pot_out, rho_max_out, fast_out
    call mesh_totals(g_mesh, hbar, nref, mass_out, kin_out, pot_out, rho_max_out, fast_out)
  end subroutine fdm_fine_test_totals

  subroutine fdm_fine_test_fluid_added(added_out)
    real(dp), intent(out) :: added_out
    added_out = g_mesh%fluid_added
  end subroutine fdm_fine_test_fluid_added

  subroutine fdm_fine_test_kick(hbar, dtau)
    real(dp), intent(in) :: hbar, dtau
    real(dp) :: c_fac, t, co, si, re, im
    integer :: lv, b, i, j, k
    c_fac = -dtau / hbar
    do lv = g_mesh%base, g_mesh%top
       associate(L => g_mesh%lev(lv))
         if (lv < g_mesh%first_wave) then
            do b = 1, L%nb
               L%psi_im(:,:,:,b) = L%psi_im(:,:,:,b) - dtau * L%phi(:,:,:,b)
            end do
         else
            do b = 1, L%nb
               do k = 0, NB - 1
                  do j = 0, NB - 1
                     do i = 0, NB - 1
                        t = c_fac * L%phi(i, j, k, b)
                        co = cos(t); si = sin(t)
                        re = L%psi_re(i, j, k, b); im = L%psi_im(i, j, k, b)
                        L%psi_re(i, j, k, b) = re * co - im * si
                        L%psi_im(i, j, k, b) = re * si + im * co
                     end do
                  end do
               end do
            end do
         end if
       end associate
    end do
  end subroutine fdm_fine_test_kick

  subroutine fdm_fine_test_momentum(hbar, mom_out)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    real(dp), intent(in) :: hbar
    real(dp), intent(out) :: mom_out(3)
    type(level_pad_t) :: xre(MAX_LEV), xim(MAX_LEV)
    integer :: lv, low_op, b, a, n_i, u, v, mc, c_lo, c_hi, idx, kind_id, info
    real(dp) :: wf, df, dg, xv, yv, p_loc(3), p_glob(3), fl_kin, fl_mom(3), h_lv
    real(dp), allocatable :: z_re(:,:,:,:), z_im(:,:,:,:)
    logical :: has_fl, has_w

    has_fl = (g_mesh%first_wave > g_mesh%base)
    has_w = (g_mesh%top >= g_mesh%first_wave)
    low_op = merge(max(g_mesh%base, g_mesh%first_wave - 1), g_mesh%base, has_fl)
    call alloc_level_pad(g_mesh, xre)
    call alloc_level_pad(g_mesh, xim)
    if (has_fl .and. has_w) then
       allocate(z_re(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_op)%nb, 1)))
       allocate(z_im(LO:HI, LO:HI, LO:HI, max(g_mesh%lev(low_op)%nb, 1)))
       call fluid_wave(g_mesh, hbar, z_re, z_im)
       call fluid_covered(g_mesh, z_re, z_im)
       xre(low_op)%a = z_re; xim(low_op)%a = z_im
       deallocate(z_re, z_im)
    end if
    do lv = g_mesh%first_wave, g_mesh%top
       xre(lv)%a = g_mesh%lev(lv)%psi_re
       xim(lv)%a = g_mesh%lev(lv)%psi_im
    end do
    if (has_w) then
       call fill_around_range(g_mesh, low_op, xre)
       call fill_around_range(g_mesh, low_op, xim)
    end if
    p_loc = 0.0d0
    do lv = g_mesh%first_wave, g_mesh%top
       associate(L => g_mesh%lev(lv))
         h_lv = L%h
         do b = 1, L%nb
            do a = 0, 2
               do v = 0, NB - 1
                  do u = 0, NB - 1
                     do n_i = 0, NB
                        if (L%at(b) == 0) then
                           kind_id = merge(R_PLAIN, R_NONE, n_i < NB)
                           wf = 1.0d0
                        else
                           kind_id = L%bb(L%at(b))%kind(n_i, 2*ishft(v,-2)+ishft(u,-2), a)
                           wf = L%bb(L%at(b))%w(n_i, u, v, a)
                        end if
                        if (kind_id == R_NONE) cycle
                        c_lo = merge(1, 0, n_i == 0)
                        c_hi = merge(4, 5, n_i == NB)
                        df = 0.0d0; dg = 0.0d0
                        do mc = c_lo, c_hi
                           idx = n_i + mc - 3
                           if (a == 0) then
                              df = df + ROW_C(mc, kind_id) * xre(lv)%a(idx, u, v, b)
                              dg = dg + ROW_C(mc, kind_id) * xim(lv)%a(idx, u, v, b)
                           else if (a == 1) then
                              df = df + ROW_C(mc, kind_id) * xre(lv)%a(v, idx, u, b)
                              dg = dg + ROW_C(mc, kind_id) * xim(lv)%a(v, idx, u, b)
                           else
                              df = df + ROW_C(mc, kind_id) * xre(lv)%a(u, v, idx, b)
                              dg = dg + ROW_C(mc, kind_id) * xim(lv)%a(u, v, idx, b)
                           end if
                        end do
                        if (a == 0) then
                           xv = 0.5d0*(xre(lv)%a(n_i-1,u,v,b) + xre(lv)%a(n_i,u,v,b))
                           yv = 0.5d0*(xim(lv)%a(n_i-1,u,v,b) + xim(lv)%a(n_i,u,v,b))
                           if (kind_id == R_PLAIN) then
                              xv = xv + 0.0625d0*(2.0d0*xv - xre(lv)%a(n_i-2,u,v,b) - xre(lv)%a(n_i+1,u,v,b))
                              yv = yv + 0.0625d0*(2.0d0*yv - xim(lv)%a(n_i-2,u,v,b) - xim(lv)%a(n_i+1,u,v,b))
                           end if
                        else if (a == 1) then
                           xv = 0.5d0*(xre(lv)%a(v,n_i-1,u,b) + xre(lv)%a(v,n_i,u,b))
                           yv = 0.5d0*(xim(lv)%a(v,n_i-1,u,b) + xim(lv)%a(v,n_i,u,b))
                           if (kind_id == R_PLAIN) then
                              xv = xv + 0.0625d0*(2.0d0*xv - xre(lv)%a(v,n_i-2,u,b) - xre(lv)%a(v,n_i+1,u,b))
                              yv = yv + 0.0625d0*(2.0d0*yv - xim(lv)%a(v,n_i-2,u,b) - xim(lv)%a(v,n_i+1,u,b))
                           end if
                        else
                           xv = 0.5d0*(xre(lv)%a(u,v,n_i-1,b) + xre(lv)%a(u,v,n_i,b))
                           yv = 0.5d0*(xim(lv)%a(u,v,n_i-1,b) + xim(lv)%a(u,v,n_i,b))
                           if (kind_id == R_PLAIN) then
                              xv = xv + 0.0625d0*(2.0d0*xv - xre(lv)%a(u,v,n_i-2,b) - xre(lv)%a(u,v,n_i+1,b))
                              yv = yv + 0.0625d0*(2.0d0*yv - xim(lv)%a(u,v,n_i-2,b) - xim(lv)%a(u,v,n_i+1,b))
                           end if
                        end if
                        p_loc(a + 1) = p_loc(a + 1) + (h_lv*h_lv / 24.0d0) * (wf / ROW_W(kind_id)) * (xv*dg - yv*df)
                     end do
                  end do
               end do
            end do
         end do
       end associate
    end do
    p_glob = p_loc
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(p_loc, p_glob, 3, MPI_DOUBLE_PRECISION, MPI_SUM, g_mesh%comm, info)
#endif
    fl_kin = 0.0d0; fl_mom = 0.0d0
    if (has_fl) call fluid_energy(g_mesh, hbar, fl_kin, fl_mom)
    mom_out = hbar * p_glob + fl_mom
    call free_level_pad(g_mesh, xre)
    call free_level_pad(g_mesh, xim)
  end subroutine fdm_fine_test_momentum

  subroutine fdm_fine_test_dt_courant(hbar, fourpi, dt_out)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    real(dp), intent(in) :: hbar, fourpi
    real(dp), intent(out) :: dt_out
    real(dp) :: h_top, top_phi, top_phi_g
    integer :: lv, b, i, j, k, info
    h_top = g_mesh%lev(g_mesh%top)%h
    top_phi = 0.0d0
    do lv = g_mesh%base, g_mesh%top
       associate(L => g_mesh%lev(lv))
         do b = 1, L%nb
            do k = 0, NB - 1
               do j = 0, NB - 1
                  do i = 0, NB - 1
                     if (is_leaf_cell(L%cv(b), i, j, k)) top_phi = max(top_phi, abs(L%phi(i,j,k,b)))
                  end do
               end do
            end do
         end do
       end associate
    end do
    top_phi_g = top_phi
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(top_phi, top_phi_g, 1, MPI_DOUBLE_PRECISION, MPI_MAX, g_mesh%comm, info)
#endif
    dt_out = min(16.0d0 * h_top * h_top / (3.0d0 * PI_DP * hbar), &
         TWOPI_DP * hbar / max(top_phi_g, 1.0d-300))
  end subroutine fdm_fine_test_dt_courant

  subroutine fdm_fine_test_build_hole_mesh(comm, n_base, max_fine_lev, hole_cells, hbar, fourpi, m_bh, x_bh, box_len, top_rel_out)
#ifndef WITHOUTMPI
    include 'mpif.h'
#endif
    integer, intent(in) :: comm, n_base, max_fine_lev
    real(dp), intent(in) :: hole_cells, hbar, fourpi, m_bh, x_bh(3), box_len
    integer, intent(out) :: top_rel_out
    integer :: lv_rel, lv, bx, by, bz, side_b, side_o, lo_o(3), cnt_o(3), q_o, d, ox(3), nx_o(3), n_raw, n_glob, i, n_loc
    integer :: b_xyz(3), ob_bit
    real(dp) :: factG, b_rad, h_lv, size_o, x_m(3)
    integer(int64), allocatable :: keys(:), loc_k(:), glob_k(:), lev_k(:,:)
    integer :: lev_n(MAX_LEV)
    integer(int64) :: ok_key, bk

    call fdm_fine_test_build_patch(comm, n_base, 0, 0, box_len)
    factG = fourpi / (2.0d0 * TWOPI_DP)
    b_rad = hbar * hbar / max(factG * m_bh, 1.0d-300)
    lev_n = 0
    allocate(lev_k(max(1, 20000), g_mesh%base : g_mesh%base + max_fine_lev))
    do lv_rel = 0, max_fine_lev - 1
       lv = g_mesh%base + lv_rel
       h_lv = box_len / dble(n_base * 2**lv_rel)
       if (b_rad >= hole_cells * h_lv) exit
       side_o = (n_base * 2**lv_rel) / 4
       size_o = 4.0d0 * h_lv
       do i = 1, 3
          x_m(i) = modulo(x_bh(i), box_len)
          lo_o(i) = floor((x_m(i) - hole_cells * h_lv) / size_o)
          cnt_o(i) = floor((x_m(i) + hole_cells * h_lv) / size_o) - lo_o(i) + 1
          if (cnt_o(i) > side_o) cnt_o(i) = side_o
       end do
       n_raw = cnt_o(1) * cnt_o(2) * cnt_o(3)
       allocate(keys(n_raw))
       do q_o = 0, n_raw - 1
          ox(1) = modulo(lo_o(1) + modulo(q_o, cnt_o(1)), side_o)
          ox(2) = modulo(lo_o(2) + modulo(q_o / cnt_o(1), cnt_o(2)), side_o)
          ox(3) = modulo(lo_o(3) + q_o / (cnt_o(1) * cnt_o(2)), side_o)
          b_xyz = ox / 2
          ob_bit = iand(ox(1), 1) + 2*iand(ox(2), 1) + 4*iand(ox(3), 1)
          keys(q_o + 1) = ior(ishft(cm_key(b_xyz(1), b_xyz(2), b_xyz(3)), 3), int(ob_bit, int64))
       end do
       call sort_unique_i64(keys, n_raw, n_glob)
       lev_n(lv + 1) = n_glob
       lev_k(1:n_glob, lv + 1) = keys(1:n_glob)
       deallocate(keys)
    end do
    top_rel_out = 0
    do lv = g_mesh%base + max_fine_lev, g_mesh%base + 1, -1
       if (lev_n(lv) > 0) then
          top_rel_out = lv - g_mesh%base
          exit
       end if
    end do
    if (top_rel_out == 0) then
       deallocate(lev_k)
       return
    end if
    ! Close 27-neighbor nesting top-down (from top down to base+1)
    do lv = g_mesh%base + top_rel_out - 1, g_mesh%base + 1, -1
       side_o = (n_base * 2**(lv - g_mesh%base)) / 4
       n_loc = lev_n(lv) + 27 * lev_n(lv + 1)
       allocate(loc_k(max(n_loc, 1)))
       n_raw = 0
       do i = 1, lev_n(lv)
          n_raw = n_raw + 1; loc_k(n_raw) = lev_k(i, lv)
       end do
       do i = 1, lev_n(lv + 1)
          ok_key = lev_k(i, lv + 1)
          call cm_key_xyz(ishft(ok_key, -3), b_xyz)
          ox = 2*b_xyz + [iand(int(ok_key),1), iand(ishft(int(ok_key),-1),1), iand(ishft(int(ok_key),-2),1)]
          do d = 0, 26
             nx_o(1) = modulo(ox(1) + modulo(d,3) - 1 + 2*side_o, 2*side_o) / 2
             nx_o(2) = modulo(ox(2) + modulo(d/3,3) - 1 + 2*side_o, 2*side_o) / 2
             nx_o(3) = modulo(ox(3) + d/9 - 1 + 2*side_o, 2*side_o) / 2
             b_xyz = nx_o / 2
             ob_bit = iand(nx_o(1),1) + 2*iand(nx_o(2),1) + 4*iand(nx_o(3),1)
             n_raw = n_raw + 1
             loc_k(n_raw) = ior(ishft(cm_key(b_xyz(1), b_xyz(2), b_xyz(3)), 3), int(ob_bit, int64))
          end do
       end do
       call sort_unique_i64(loc_k, n_raw, n_glob)
       lev_n(lv) = n_glob
       lev_k(1:n_glob, lv) = loc_k(1:n_glob)
       deallocate(loc_k)
    end do
    g_mesh%top = g_mesh%base + top_rel_out
    do lv = g_mesh%base + 1, g_mesh%top
       call build_level_from_glob_keys(g_mesh, lv, lev_k(1:lev_n(lv), lv), lev_n(lv), &
            n_base * 2**(lv - g_mesh%base), box_len)
    end do
    call finalize_topology(g_mesh)
    deallocate(lev_k)
  end subroutine fdm_fine_test_build_hole_mesh

end module fdm_fine_wave
