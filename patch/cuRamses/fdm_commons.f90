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

  ! CosmoLag-style composite fine-wave runtime state (fdm_kinetic=2)
  integer(kind=8)::fdm_fine_topology_ver = 0_8
  real(dp)::fdm_pending_dt = 0.0d0
  real(dp)::fdm_pending_dt_sink = 0.0d0
  real(dp)::fdm_remesh_loss = 0.0d0
  real(dp)::fdm_fast_share = 0.0d0
  real(dp)::fdm_norm_init = 0.0d0
  real(dp)::fdm_bohr_cells = 0.0d0
  integer ::fdm_turns(3) = 0
  integer ::fdm_last_cheb_terms = 0
  logical ::fdm_remesh_in_progress = .false.
  logical ::fdm_psi_ready = .false.

  ! Physical constants (CGS)
  real(dp),parameter::hbar_cgs = 1.0545718d-27   ! erg s
  real(dp),parameter::eV_to_erg = 1.602176634d-12 ! erg/eV
  real(dp),parameter::c_light = 2.99792458d10     ! cm/s

end module fdm_commons
