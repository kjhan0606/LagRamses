!################################################################
! Fuzzy Dark Matter (FDM) commons module
! Stores parameters and shared state for the Schrödinger-Poisson solver
!################################################################
module fdm_commons
  use amr_commons, only: dp
  implicit none

  ! Computed at runtime from m_axion and code units
  real(dp)::hbar_code = 0.0d0   ! Effective hbar in code units

  ! FDM drift ghost-exchange A/B switches (legacy paths by default)
  logical::fdm_ghost2 = .false.
  logical::fdm_ghost2_rev = .false.

  ! Temporary state for the two-level HJM-parent subcycle.
  real(dp),allocatable :: fdm_parent_rho_pred(:),fdm_parent_action_pred(:),fdm_parent_credit(:)
  real(dp),allocatable :: fdm_parent_start_phi(:)
  integer,allocatable :: fdm_parent_cells(:)
  real(dp) :: fdm_parent_cap,fdm_predictor_fraction,fdm_child_elapsed
  integer :: fdm_child_calls

  ! Physical constants (CGS)
  real(dp),parameter::hbar_cgs = 1.0545718d-27   ! erg s
  real(dp),parameter::eV_to_erg = 1.602176634d-12 ! erg/eV
  real(dp),parameter::c_light = 2.99792458d10     ! cm/s

end module fdm_commons
