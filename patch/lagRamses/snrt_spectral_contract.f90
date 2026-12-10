! Native multigroup spectral contract for the SNRT source/chemistry boundary.
!
! The photon state is indexed by group number, so changing the group table
! without changing the state checkpoint and source closure together would
! silently change the physical meaning of an existing run.  This module owns
! the selected generated group dimensions and loads all source-dependent moments
! from an explicit Fortran namelist.  It deliberately does not parse JSON in
! the RAMSES process; the JSON ledger remains the review/provenance sidecar.
!
! The group count, edges and profile identity come from the selected generated
! build profile; every runtime input must match that compiled profile.
! A reference-control contract requires the explicit
! SNRT_ALLOW_REFERENCE_CONTROL=1 opt-in. Candidate SEDs remain
! runtime-inadmissible; one fixed 25-group candidate may enter a separate
! bounded diagnostic only after the driver validates its complete fresh M5
! fixture collectively on every rank.
module snrt_spectral_contract
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use amr_parameters, only: dp
  use snrt_group_profile, only: snrt_ngroups,snrt_nedges,snrt_group_edges_ev, &
       snrt_group_set_id,snrt_group_edges_sha256,snrt_group_profile_runtime_admissible, &
       snrt_group_source_binding_required,snrt_group_expected_source_id, &
       snrt_group_expected_source_sha256,snrt_group_expected_source_commit_binding, &
       snrt_group_expected_source_approval_id,snrt_group_expected_source_status, &
       snrt_group_expected_fraction_semantics,snrt_group_expected_mean_energy_ev, &
       snrt_group_expected_energy_fraction,snrt_group_chimes_atomic_bank_sha256, &
       snrt_group_chimes_molecular_bank_sha256
  implicit none

  private

  public :: snrt_ngroups,snrt_nedges,snrt_group_edges_ev,snrt_group_set_id,snrt_group_edges_sha256
  public :: snrt_group_profile_runtime_admissible
  character(len=*), parameter, public :: snrt_group_interval_convention = &
       'left_closed_right_open_except_final_closed'

  integer, parameter, public :: snrt_spectral_contract_ok = 0
  integer, parameter, public :: snrt_spectral_contract_err_missing = 1
  integer, parameter, public :: snrt_spectral_contract_err_open = 2
  integer, parameter, public :: snrt_spectral_contract_err_read = 3
  integer, parameter, public :: snrt_spectral_contract_err_version = 4
  integer, parameter, public :: snrt_spectral_contract_err_identity = 5
  integer, parameter, public :: snrt_spectral_contract_err_status = 6
  integer, parameter, public :: snrt_spectral_contract_err_edges = 7
  integer, parameter, public :: snrt_spectral_contract_err_values = 8
  integer, parameter, public :: snrt_spectral_contract_err_not_loaded = 9
  integer, parameter, public :: snrt_spectral_contract_err_fraction_semantics = 10

  character(len=*), parameter, public :: snrt_spectral_status_reference = &
       'reference_control'
  character(len=*), parameter, public :: snrt_spectral_status_candidate = &
       'candidate_explicit_sed'
  character(len=*), parameter, public :: snrt_spectral_status_production = &
       'approved_production'

  ! These are populated only after a complete contract passes validation.
  ! The H I array retains the historical public name used by the driver.
  real(dp), save, public :: snrt_group_mean_energy_ev(snrt_ngroups) = 0.0d0
  real(dp), save, public :: snrt_group_energy_fraction(snrt_ngroups) = 0.0d0
  real(dp), save, public :: snrt_group_cross_section_cm2(snrt_ngroups) = 0.0d0
  real(dp), save, public :: snrt_group_cross_section_hei_cm2(snrt_ngroups) = 0.0d0
  real(dp), save, public :: snrt_group_cross_section_heii_cm2(snrt_ngroups) = 0.0d0
  real(dp), save, public :: snrt_group_photoelectron_excess_energy_ev(snrt_ngroups) = 0.0d0
  real(dp), save, public :: snrt_group_photoelectron_excess_hei_ev(snrt_ngroups) = 0.0d0
  real(dp), save, public :: snrt_group_photoelectron_excess_heii_ev(snrt_ngroups) = 0.0d0
  real(dp), save, public :: snrt_group_energy_fraction_sum = 0.0d0
  real(dp), save, public :: snrt_group_unrepresented_energy_fraction = 1.0d0

  logical, save, public :: snrt_spectral_contract_loaded = .false.
  logical, save, public :: snrt_spectral_contract_layout_only = .false.
  logical, save, public :: snrt_spectral_contract_runtime_allowed = .false.
  ! A restricted candidate fixture may execute transport without becoming a
  ! production-admissible profile. Checkpoint/source-production paths continue
  ! to consult runtime_allowed, which deliberately stays false for candidates.
  logical, save, public :: snrt_spectral_contract_diagnostic_allowed = .false.
  character(len=64), save, public :: snrt_spectral_contract_status = ''
  character(len=128), save, public :: snrt_spectral_contract_source_id = ''
  character(len=128), save, public :: snrt_spectral_contract_source_sha256 = ''
  character(len=128), save, public :: snrt_spectral_contract_source_commit_binding = ''
  character(len=128), save, public :: snrt_spectral_contract_approval_id = ''
  character(len=64), save, public :: snrt_spectral_contract_group_set_id = ''
  character(len=128), save, public :: snrt_spectral_contract_group_edges_sha256 = ''
  character(len=128), save, public :: snrt_spectral_contract_interval_convention = ''
  character(len=64), save, public :: snrt_spectral_contract_fraction_semantics = ''
  character(len=256), save, public :: snrt_spectral_contract_error_message = ''

  public :: snrt_spectral_contract_load
  public :: snrt_spectral_contract_load_from_environment
  public :: snrt_spectral_contract_validate_values
  public :: snrt_spectral_contract_source_identity_matches
  public :: snrt_spectral_contract_error_name
  public :: snrt_spectral_contract_checkpoint_identity_matches
  public :: snrt_spectral_contract_execution_allowed
  public :: snrt_spectral_candidate_25g_diagnostic_requested
  public :: snrt_spectral_candidate_25g_diagnostic_checkpoint_requested
  public :: snrt_spectral_contract_set_diagnostic_fixture_validated
  public :: snrt_band_enabled,snrt_node_secondaries_enabled,snrt_band_kind,snrt_d03_band_enabled
  public :: snrt_fe_band_enabled,snrt_grain_band_bins
  public :: snrt_chimes_band_enabled
  public :: snrt_chimes_cold_enabled
  public :: snrt_chimes_transition_enabled
  public :: snrt_chimes_d03_absorption_enabled
  public :: snrt_chimes_candidate_d03_absorption_selected
  character(len=*),parameter,public :: snrt_chimes_atomization_sha256 = &
       '0bfa808eda56b7ea41b1a9e083e5379106caa2960f4b8a242f6e2e902606a045'
  character(len=*),parameter,public :: snrt_chimes_molecular_sha256 = &
       snrt_group_chimes_molecular_bank_sha256
  character(len=*),parameter,public :: snrt_chimes_bank_sha256 = &
       snrt_group_chimes_atomic_bank_sha256
  character(len=64),save,public :: snrt_band_model='hhe_maxent64_v1'
  logical,save :: node_secondaries=.false.
  logical,save :: d03_band=.false.
  logical,save :: fe_band=.false.
  logical,save :: chimes_band=.false.
  logical,save :: chimes_cold=.false.
  logical,save :: chimes_transition=.false.
  logical,save :: chimes_d03_absorption=.false.

contains

  logical function snrt_band_enabled() result(enabled)
    ! Latched before any RT state or restart is admitted. No per-cell getenv.
    logical,save :: resolved=.false.,selected=.false.
    character(len=64)::value
    integer::status,length
    if(.not.resolved)then
       value=''
       call get_environment_variable('SNRT_SPECTRAL_MODEL',value,length=length,status=status)
       if(status==1)then
          selected=.false.
       else if(status/=0)then
          error stop 'SNRT_SPECTRAL_MODEL could not be read'
       else
          select case(trim(value))
          case('','fixed');selected=.false.
          case('hhe_maxent64_v1');selected=.true.
          case('hhe_maxent64_fs2010_v1')
             selected=.true.;node_secondaries=.true.;snrt_band_model=trim(value)
          case('hhe_d03_maxent128_fs2010_v1')
             selected=.true.;node_secondaries=.true.;d03_band=.true.;snrt_band_model=trim(value)
          case('hhe_d03_fe_maxent128_fs2010_v1')
             selected=.true.;node_secondaries=.true.;d03_band=.true.;fe_band=.true.;snrt_band_model=trim(value)
          case('chimes_hot_atomic_maxent128_fs2010_v1')
             selected=.true.;chimes_band=.true.;snrt_band_model=trim(value)
          case('chimes_hot_atomic_d03_absorption_diag_v1')
             if(trim(snrt_group_set_id)/='snrt_agn25_joint_diag_20261102_v1') &
                  error stop 'D03+atomic diagnostic receiver requires the exact 25-group candidate profile'
             selected=.true.;chimes_band=.true.;d03_band=.true.;chimes_d03_absorption=.true.
             snrt_band_model=trim(value)
          case('chimes_cold_d03_maxent128_fs2010_v1')
             selected=.true.;chimes_band=.true.;chimes_cold=.true.;d03_band=.true.;snrt_band_model=trim(value)
             node_secondaries=.true.
          case('chimes_transition_d03_maxent128_fs2010_v1')
             selected=.true.;chimes_band=.true.;chimes_cold=.true.;d03_band=.true.;snrt_band_model=trim(value)
             node_secondaries=.true.;chimes_transition=.true.
          case default;error stop 'Unknown SNRT_SPECTRAL_MODEL; see NATIVE_RUNTIME.md'
          end select
       endif
#ifdef SNRT_CHIMES
       if(selected.and..not.chimes_band)error stop 'HHe spectral modes require CHIMES=0'
#else
       if(chimes_band)error stop 'Hot atomic spectral mode requires CHIMES=1'
#endif
#ifdef DUST_LIVE
       if(selected.and..not.(d03_band.or.chimes_band))error stop 'HHe-only spectral modes require DUST_LIVE=0'
#else
       if(d03_band)error stop 'D03 spectral mode requires DUST_LIVE=1'
       if(chimes_band)error stop 'Hot atomic spectral mode requires DUST_LIVE=1 carrier layout (zero dust)'
#endif
       resolved=.true.
    endif
    enabled=selected
  end function snrt_band_enabled

  logical function snrt_node_secondaries_enabled() result(enabled)
    logical::band
    band=snrt_band_enabled()
    enabled=band.and.node_secondaries
  end function

  logical function snrt_d03_band_enabled() result(enabled)
    logical::band
    band=snrt_band_enabled()
    enabled=band.and.d03_band
  end function

  integer function snrt_band_kind() result(kind)
    kind=0
    if(snrt_band_enabled())kind=1
    if(node_secondaries)kind=2
    if(d03_band)kind=3
    if(fe_band)kind=4
    if(chimes_band)kind=5
    if(chimes_cold)kind=6
    if(chimes_transition)kind=7
  end function

  logical function snrt_chimes_transition_enabled() result(enabled)
    logical::band
    band=snrt_band_enabled()
    enabled=band.and.chimes_transition
  end function

  logical function snrt_chimes_d03_absorption_enabled() result(enabled)
    logical::band
    band=snrt_band_enabled()
    enabled=band.and.chimes_d03_absorption
  end function

  logical function snrt_chimes_candidate_d03_absorption_selected() result(enabled)
    ! Restricted 25-group D03 receiver: either the hot atomic diagnostic or
    ! the existing cold/transition CHIMES receiver.  This selector never
    ! grants runtime admission; the driver separately validates the exact
    ! source-bound diagnostic contract before enabling the transaction.
    enabled=snrt_spectral_candidate_25g_diagnostic_requested().and. &
         snrt_chimes_band_enabled().and.snrt_d03_band_enabled().and. &
         (snrt_chimes_d03_absorption_enabled().or.snrt_chimes_transition_enabled())
  end function

  logical function snrt_chimes_cold_enabled() result(enabled)
    logical::band
    band=snrt_band_enabled()
    enabled=band.and.chimes_cold
  end function

  logical function snrt_chimes_band_enabled() result(enabled)
    logical::band
    band=snrt_band_enabled()
    enabled=band.and.chimes_band
  end function

  logical function snrt_fe_band_enabled() result(enabled)
    logical::band
    band=snrt_band_enabled()
    enabled=band.and.fe_band
  end function

  integer function snrt_grain_band_bins() result(n)
    n=4
    if(snrt_fe_band_enabled())n=6
  end function

  subroutine snrt_spectral_contract_load(filename, ierr)
    character(len=*), intent(in) :: filename
    integer, intent(out) :: ierr

    integer :: unit, open_ierr, read_ierr
    character(len=256) :: read_message
    integer :: contract_version
    character(len=64) :: contract_status
    character(len=128) :: source_id, source_sha256, source_commit_binding
    character(len=128) :: approval_id
    character(len=64) :: group_set_id
    character(len=128) :: edges_sha256, interval_convention
    character(len=64) :: fraction_semantics
    logical :: layout_only
    real(dp) :: edges_input(snrt_nedges)
    real(dp) :: mean_input(snrt_ngroups), fraction_input(snrt_ngroups)
    real(dp) :: hi_input(snrt_ngroups), hei_input(snrt_ngroups)
    real(dp) :: heii_input(snrt_ngroups)
    real(dp) :: excess_hi_input(snrt_ngroups), excess_hei_input(snrt_ngroups)
    real(dp) :: excess_heii_input(snrt_ngroups)

    namelist /snrt_group_contract/ contract_version, contract_status, source_id, &
         source_sha256, source_commit_binding, approval_id, group_set_id, edges_sha256, &
         interval_convention, fraction_semantics, edges_input, &
         mean_input, fraction_input, hi_input, hei_input, heii_input, &
         excess_hi_input, excess_hei_input, excess_heii_input

    call snrt_spectral_contract_reset()
    ierr = snrt_spectral_contract_ok
    if (len_trim(filename) == 0) then
       ierr = snrt_spectral_contract_err_missing
       snrt_spectral_contract_error_message = 'contract path is empty'
       return
    end if
    contract_version = 0
    contract_status = ''
    source_id = ''
    source_sha256 = ''
    source_commit_binding = ''
    approval_id = ''
    group_set_id = ''
    edges_sha256 = ''
    interval_convention = ''
    fraction_semantics = ''
    edges_input = -1.0d0
    mean_input = -1.0d0
    fraction_input = -1.0d0
    hi_input = -1.0d0
    hei_input = -1.0d0
    heii_input = -1.0d0
    excess_hi_input = -1.0d0
    excess_hei_input = -1.0d0
    excess_heii_input = -1.0d0

    open(newunit=unit, file=trim(filename), status='old', action='read', &
         form='formatted', iostat=open_ierr)
    if (open_ierr /= 0) then
       ierr = snrt_spectral_contract_err_open
       snrt_spectral_contract_error_message = 'contract file could not be opened'
       return
    end if
    read_message = ''
    read(unit, nml=snrt_group_contract, iostat=read_ierr, iomsg=read_message)
    close(unit)
    if (read_ierr /= 0) then
       snrt_spectral_contract_error_message = trim(read_message)
       ierr = snrt_spectral_contract_err_read
       return
    end if
    if (contract_version /= 1 .and. contract_version /= 2) then
       ierr = snrt_spectral_contract_err_version
       snrt_spectral_contract_error_message = 'snrt_group_contract requires version 1 or 2'
       return
    end if
    layout_only = contract_version == 2
    if (.not. snrt_spectral_status_is_known(contract_status)) then
       ierr = snrt_spectral_contract_err_status
       snrt_spectral_contract_error_message = 'contract status is not recognized'
       return
    end if
    if (.not. valid_identity(source_id, source_sha256, source_commit_binding, &
         approval_id, edges_sha256)) then
       ierr = snrt_spectral_contract_err_identity
       snrt_spectral_contract_error_message = &
            'source/hash/commit/approval identity is incomplete or malformed'
       return
    end if
    if (snrt_group_source_binding_required) then
       if (.not. snrt_spectral_contract_source_identity_matches(source_id, source_sha256, &
            source_commit_binding, approval_id, contract_status, fraction_semantics)) then
          ierr = snrt_spectral_contract_err_identity
          snrt_spectral_contract_error_message = &
               'source identity does not match the source contract compiled for this SNRT profile'
          return
       end if
    end if
    if (len_trim(group_set_id) == 0) then
       if (trim(snrt_group_set_id) /= 'snrt_agn9_v1') then
          ierr = snrt_spectral_contract_err_identity
          snrt_spectral_contract_error_message = &
               'legacy group contract is admissible only with compiled snrt_agn9_v1'
          return
       end if
    else if (trim(group_set_id) /= trim(snrt_group_set_id)) then
       ierr = snrt_spectral_contract_err_identity
       snrt_spectral_contract_error_message = &
            'group_set_id does not match the compiled SNRT group profile'
       return
    end if
    if (.not. snrt_spectral_fraction_semantics_is_known(fraction_semantics)) then
       ierr = snrt_spectral_contract_err_fraction_semantics
       snrt_spectral_contract_error_message = &
            'fraction_semantics must be intrinsic or escaped'
       return
    end if
    if (trim(edges_sha256) /= trim(snrt_group_edges_sha256) .or. &
         trim(interval_convention) /= trim(snrt_group_interval_convention)) then
       ierr = snrt_spectral_contract_err_edges
       snrt_spectral_contract_error_message = &
            'edge digest or interval convention does not match compiled group profile'
       return
    end if
    if (layout_only) then
       if (trim(group_set_id) /= 'snrt_agn9_v1' .or. snrt_group_source_binding_required .or. &
            trim(source_id) /= 'snrt_agn9_v1_group_layout' .or. &
            trim(source_sha256) /= trim(snrt_group_edges_sha256) .or. &
            trim(contract_status) == snrt_spectral_status_candidate) then
          ierr = snrt_spectral_contract_err_identity
          snrt_spectral_contract_error_message = 'stellar-only contract requires the compiled nine-group layout identity'
          return
       end if
       if (any([mean_input, fraction_input, hi_input, hei_input, heii_input, &
            excess_hi_input, excess_hei_input, excess_heii_input] /= -1.0d0)) then
          ierr = snrt_spectral_contract_err_values
          snrt_spectral_contract_error_message = 'stellar-only layout cannot supply grey or AGN source coefficients'
          return
       end if
       if (.not. spectral_edges_match(edges_input)) ierr = snrt_spectral_contract_err_edges
    else
       call snrt_spectral_contract_validate_values(edges_input, mean_input, fraction_input, &
            hi_input, hei_input, heii_input, excess_hi_input, excess_hei_input, &
            excess_heii_input, ierr)
    end if
    if (ierr /= snrt_spectral_contract_ok) then
       snrt_spectral_contract_error_message = &
            trim(snrt_spectral_contract_error_name(ierr))
       return
    end if
    if (snrt_group_source_binding_required) then
       ! Source identity alone cannot stop a stale or edited namelist from
       ! reusing the right hashes with different spectral moments. Bind the
       ! actual source N/E data to the verified moments ledger at load time.
       if (any(abs(mean_input - snrt_group_expected_mean_energy_ev) > &
            64.0d0*epsilon(1.0d0)*max(abs(snrt_group_expected_mean_energy_ev),1.0d0)) .or. &
            any(abs(fraction_input - snrt_group_expected_energy_fraction) > &
            64.0d0*epsilon(1.0d0)*max(abs(snrt_group_expected_energy_fraction),1.0d0))) then
          ierr = snrt_spectral_contract_err_identity
          snrt_spectral_contract_error_message = &
               'runtime source means/fractions do not match the bound source moments ledger'
          return
       end if
    end if

    if (.not. layout_only) then
       snrt_group_mean_energy_ev = mean_input
       snrt_group_energy_fraction = fraction_input
       snrt_group_cross_section_cm2 = hi_input
       snrt_group_cross_section_hei_cm2 = hei_input
       snrt_group_cross_section_heii_cm2 = heii_input
       snrt_group_photoelectron_excess_energy_ev = excess_hi_input
       snrt_group_photoelectron_excess_hei_ev = excess_hei_input
       snrt_group_photoelectron_excess_heii_ev = excess_heii_input
       snrt_group_energy_fraction_sum = sum(fraction_input)
       snrt_group_unrepresented_energy_fraction = max(0.0d0, &
            1.0d0 - snrt_group_energy_fraction_sum)
    end if
    snrt_spectral_contract_layout_only = layout_only
    snrt_spectral_contract_status = trim(contract_status)
    snrt_spectral_contract_source_id = trim(source_id)
    snrt_spectral_contract_source_sha256 = trim(source_sha256)
    snrt_spectral_contract_source_commit_binding = trim(source_commit_binding)
    snrt_spectral_contract_approval_id = trim(approval_id)
    snrt_spectral_contract_group_set_id = trim(snrt_group_set_id)
    snrt_spectral_contract_group_edges_sha256 = trim(edges_sha256)
    snrt_spectral_contract_interval_convention = trim(interval_convention)
    snrt_spectral_contract_fraction_semantics = trim(fraction_semantics)
    snrt_spectral_contract_loaded = .true.
    snrt_spectral_contract_runtime_allowed = snrt_group_profile_runtime_admissible .and. &
         runtime_status_allowed(contract_status) .and. trim(fraction_semantics) == 'escaped'
    ! The exact opt-in is necessary but not sufficient. The driver latches
    ! this permission only after validating the complete fresh M5 fixture on
    ! every MPI rank.
    snrt_spectral_contract_diagnostic_allowed = .false.
    if (runtime_status_allowed(contract_status) .and. &
         trim(fraction_semantics) /= 'escaped') then
       snrt_spectral_contract_error_message = &
            'resolved-domain SNRT requires escaped fraction semantics'
    end if
  end subroutine snrt_spectral_contract_load

  subroutine snrt_spectral_contract_load_from_environment(ierr)
    integer, intent(out) :: ierr
    character(len=1024) :: filename
    integer :: length, env_status

    filename = ''
    call get_environment_variable('SNRT_GROUP_CONTRACT', filename, &
         length=length, status=env_status)
    if (env_status /= 0 .or. length <= 0) then
       call snrt_spectral_contract_reset()
       ierr = snrt_spectral_contract_err_missing
       snrt_spectral_contract_error_message = &
            'SNRT_GROUP_CONTRACT is not set'
       return
    end if
    call snrt_spectral_contract_load(filename(1:length), ierr)
  end subroutine snrt_spectral_contract_load_from_environment

  subroutine snrt_spectral_contract_reset()
    snrt_group_mean_energy_ev = 0.0d0
    snrt_group_energy_fraction = 0.0d0
    snrt_group_cross_section_cm2 = 0.0d0
    snrt_group_cross_section_hei_cm2 = 0.0d0
    snrt_group_cross_section_heii_cm2 = 0.0d0
    snrt_group_photoelectron_excess_energy_ev = 0.0d0
    snrt_group_photoelectron_excess_hei_ev = 0.0d0
    snrt_group_photoelectron_excess_heii_ev = 0.0d0
    snrt_group_energy_fraction_sum = 0.0d0
    snrt_group_unrepresented_energy_fraction = 1.0d0
    snrt_spectral_contract_loaded = .false.
    snrt_spectral_contract_layout_only = .false.
    snrt_spectral_contract_runtime_allowed = .false.
    snrt_spectral_contract_diagnostic_allowed = .false.
    snrt_spectral_contract_status = ''
    snrt_spectral_contract_source_id = ''
    snrt_spectral_contract_source_sha256 = ''
    snrt_spectral_contract_source_commit_binding = ''
    snrt_spectral_contract_approval_id = ''
    snrt_spectral_contract_group_set_id = ''
    snrt_spectral_contract_group_edges_sha256 = ''
    snrt_spectral_contract_interval_convention = ''
    snrt_spectral_contract_fraction_semantics = ''
    snrt_spectral_contract_error_message = ''
  end subroutine snrt_spectral_contract_reset

  subroutine snrt_spectral_contract_validate_values(edges, mean_energy, fraction, hi, hei, &
       heii, excess_hi, excess_hei, excess_heii, ierr)
    real(dp), intent(in) :: edges(:), mean_energy(:), fraction(:), hi(:), hei(:)
    real(dp), intent(in) :: heii(:), excess_hi(:), excess_hei(:), excess_heii(:)
    integer, intent(out) :: ierr
    logical :: candidate_chimes_owns_hhe

    ierr = snrt_spectral_contract_ok
    if (size(edges) /= snrt_nedges .or. size(mean_energy) /= snrt_ngroups .or. &
         size(fraction) /= snrt_ngroups .or. size(hi) /= snrt_ngroups .or. &
         size(hei) /= snrt_ngroups .or. size(heii) /= snrt_ngroups .or. &
         size(excess_hi) /= snrt_ngroups .or. size(excess_hei) /= snrt_ngroups .or. &
         size(excess_heii) /= snrt_ngroups) then
       ierr = snrt_spectral_contract_err_values
       return
    end if
    if (.not. spectral_edges_match(edges)) then
       ierr = snrt_spectral_contract_err_edges
       return
    end if
    if (any(.not. ieee_is_finite(mean_energy)) .or. &
         any(.not. ieee_is_finite(fraction)) .or. &
         any(.not. ieee_is_finite(hi)) .or. any(.not. ieee_is_finite(hei)) .or. &
         any(.not. ieee_is_finite(heii)) .or. &
         any(.not. ieee_is_finite(excess_hi)) .or. &
         any(.not. ieee_is_finite(excess_hei)) .or. &
         any(.not. ieee_is_finite(excess_heii))) then
       ierr = snrt_spectral_contract_err_values
       return
    end if
    if (any(mean_energy < edges(:snrt_ngroups)) .or. &
         any(mean_energy > edges(2:))) then
       ierr = snrt_spectral_contract_err_values
       return
    end if
    if (any(fraction < 0.0d0) .or. sum(fraction) <= 0.0d0 .or. &
         sum(fraction) > 1.0d0 + 1.0d-12) then
       ierr = snrt_spectral_contract_err_values
       return
    end if
    if (any(hi < 0.0d0) .or. any(hei < 0.0d0) .or. any(heii < 0.0d0) .or. &
         any(excess_hi < 0.0d0) .or. any(excess_hei < 0.0d0) .or. &
         any(excess_heii < 0.0d0)) then
       ierr = snrt_spectral_contract_err_values
       return
    end if

    candidate_chimes_owns_hhe = trim(snrt_group_set_id) == &
         'snrt_agn25_joint_diag_20261102_v1' .and. &
         .not. snrt_group_profile_runtime_admissible .and. &
         snrt_group_source_binding_required .and. &
         trim(snrt_group_expected_source_id) == &
         'snrt_agn25_joint_diag_20261102_v1_su_m8_mdotm1_fesc1' .and. &
         trim(snrt_group_expected_source_status) == snrt_spectral_status_candidate .and. &
         snrt_chimes_candidate_d03_absorption_selected()
    if (candidate_chimes_owns_hhe) then
       ! In this exact candidate receiver, CHIMES atomic shells own H/He
       ! absorption and D03 is applied competitively at the same nodes.  The
       ! legacy grey tables must therefore be identically zero; accepting
       ! populated arrays here would invite a double sink.
       if (any(hi /= 0.0d0) .or. any(hei /= 0.0d0) .or. any(heii /= 0.0d0) .or. &
            any(excess_hi /= 0.0d0) .or. any(excess_hei /= 0.0d0) .or. &
            any(excess_heii /= 0.0d0)) ierr = snrt_spectral_contract_err_values
       if (ierr /= snrt_spectral_contract_ok) return
    else
       call validate_species_table(edges, hi, excess_hi, 13.6d0, ierr)
       if (ierr /= snrt_spectral_contract_ok) return
       call validate_species_table(edges, hei, excess_hei, 24.59d0, ierr)
       if (ierr /= snrt_spectral_contract_ok) return
       call validate_species_table(edges, heii, excess_heii, 54.42d0, ierr)
    end if
  end subroutine snrt_spectral_contract_validate_values

  logical function spectral_edges_match(edges) result(matches)
    real(dp), intent(in) :: edges(:)
    real(dp), parameter :: relative_tolerance = 1.0d-12, absolute_tolerance = 1.0d-14

    matches = .false.
    if (size(edges) /= snrt_nedges) return
    if (any(.not. ieee_is_finite(edges)) .or. any(edges <= 0.0d0) .or. &
         any(edges(2:) <= edges(:snrt_ngroups))) return
    matches = all(abs(edges - snrt_group_edges_ev) <= &
         absolute_tolerance + relative_tolerance * max(abs(edges), abs(snrt_group_edges_ev)))
  end function spectral_edges_match

  subroutine validate_species_table(edges, cross_section, excess_energy, &
       threshold, ierr)
    real(dp), intent(in) :: edges(:), cross_section(:), excess_energy(:)
    real(dp), intent(in) :: threshold
    integer, intent(out) :: ierr
    integer :: igroup
    real(dp), parameter :: tolerance = 1.0d-12
    ! The largest threshold-adjacent primordial cross section in the
    ! supported H/He tables is about 7.4e-18 cm^2 (He I).  A 1e-17 ceiling
    ! leaves a conservative factor-of-two margin for group averaging while
    ! rejecting a one-decade decimal slip in a reference-scale value.
    real(dp), parameter :: max_cross_section_cm2 = 1.0d-17
    real(dp) :: max_excess_energy

    ierr = snrt_spectral_contract_ok
    do igroup = 1, snrt_ngroups
       if (edges(igroup+1) <= threshold + tolerance) then
          ! Cross sections are in cm^2 and can be far below 1e-12; any
          ! positive sub-threshold value is an actual opacity bug, not a
          ! floating-point noise that should be tolerated.
          if (cross_section(igroup) > 0.0d0 .or. &
               excess_energy(igroup) > 0.0d0) then
             ierr = snrt_spectral_contract_err_values
             return
          end if
       else if (edges(igroup) >= threshold - tolerance) then
          ! The group-averaged cross section is bounded conservatively above
          ! the largest primordial H/He photoionization cross section.  The
          ! excess energy is an absorber-weighted mean and cannot exceed the
          ! top of this group's interval measured from the threshold.  These
          ! upper bounds catch a decimal/transcription error that positivity
          ! checks alone would admit.
          max_excess_energy = max(0.0d0, edges(igroup+1) - threshold)
          if (cross_section(igroup) > max_cross_section_cm2 .or. &
               excess_energy(igroup) > max_excess_energy + &
               tolerance * max(1.0d0, abs(max_excess_energy))) then
             ierr = snrt_spectral_contract_err_values
             return
          end if
          if (cross_section(igroup) <= 0.0d0 .or. excess_energy(igroup) <= 0.0d0) then
             ierr = snrt_spectral_contract_err_values
             return
          end if
       end if
    end do
  end subroutine validate_species_table

  logical function valid_identity(source_id, source_sha256, source_commit_binding, &
       approval_id, edges_sha256)
    character(len=*), intent(in) :: source_id, source_sha256
    character(len=*), intent(in) :: source_commit_binding, approval_id, edges_sha256

    valid_identity = len_trim(source_id) > 0 .and. &
         len_trim(approval_id) > 0 .and. is_hex(source_sha256, 64) .and. &
         is_hex(source_commit_binding, 40) .and. is_hex(edges_sha256, 64)
  end function valid_identity

  logical function snrt_spectral_contract_source_identity_matches(source_id, source_sha256, &
       source_commit_binding, approval_id, contract_status, fraction_semantics)
    character(len=*), intent(in) :: source_id, source_sha256, source_commit_binding
    character(len=*), intent(in) :: approval_id, contract_status, fraction_semantics

    snrt_spectral_contract_source_identity_matches = snrt_group_source_binding_required .and. &
         trim(source_id) == trim(snrt_group_expected_source_id) .and. &
         trim(source_sha256) == trim(snrt_group_expected_source_sha256) .and. &
         trim(source_commit_binding) == trim(snrt_group_expected_source_commit_binding) .and. &
         trim(approval_id) == trim(snrt_group_expected_source_approval_id) .and. &
         trim(contract_status) == trim(snrt_group_expected_source_status) .and. &
         trim(fraction_semantics) == trim(snrt_group_expected_fraction_semantics)
  end function snrt_spectral_contract_source_identity_matches

  logical function is_hex(value, required_length)
    character(len=*), intent(in) :: value
    integer, intent(in) :: required_length
    integer :: i

    is_hex = len_trim(value) == required_length
    if (.not. is_hex) return
    do i = 1, required_length
       if (index('0123456789abcdefABCDEF', value(i:i)) == 0) then
          is_hex = .false.
          return
       end if
    end do
  end function is_hex

  logical function snrt_spectral_status_is_known(status)
    character(len=*), intent(in) :: status

    snrt_spectral_status_is_known = trim(status) == snrt_spectral_status_reference .or. &
         trim(status) == snrt_spectral_status_candidate .or. &
         trim(status) == snrt_spectral_status_production
  end function snrt_spectral_status_is_known

  logical function snrt_spectral_fraction_semantics_is_known(semantics)
    character(len=*), intent(in) :: semantics

    snrt_spectral_fraction_semantics_is_known = &
         trim(semantics) == 'intrinsic' .or. trim(semantics) == 'escaped'
  end function snrt_spectral_fraction_semantics_is_known

  logical function runtime_status_allowed(status)
    character(len=*), intent(in) :: status
    character(len=16) :: opt_in
    integer :: opt_in_length, opt_in_status

    runtime_status_allowed = trim(status) == snrt_spectral_status_production
    if (trim(status) /= snrt_spectral_status_reference) return

    opt_in = ''
    opt_in_length = 0
    call get_environment_variable('SNRT_ALLOW_REFERENCE_CONTROL', opt_in, &
         length=opt_in_length, status=opt_in_status)
    ! Do not rely on Fortran short-circuit evaluation: an overlong value can
    ! report its full length while the destination is only len(opt_in).
    if (opt_in_status /= 0 .or. opt_in_length <= 0 .or. &
         opt_in_length > len(opt_in)) return
    runtime_status_allowed = trim(opt_in(1:opt_in_length)) == '1'
  end function runtime_status_allowed

  logical function snrt_spectral_candidate_25g_diagnostic_requested()
    character(len=8) :: opt_in
    integer :: opt_in_length, opt_in_status

    snrt_spectral_candidate_25g_diagnostic_requested = .false.
    if (snrt_group_profile_runtime_admissible .or. &
         trim(snrt_group_set_id) /= 'snrt_agn25_joint_diag_20261102_v1') return
    if (.not. snrt_group_source_binding_required) return
    if (trim(snrt_group_expected_source_id) /= &
         'snrt_agn25_joint_diag_20261102_v1_su_m8_mdotm1_fesc1' .or. &
         trim(snrt_group_expected_source_sha256) /= &
         '658583a70de61273c05b8bac039366cec3c351ed4baafb52e120dd6aefa8ba70' .or. &
         trim(snrt_group_expected_source_commit_binding) /= &
         '200dbbf4e606bbf4a7d6d72c7883951940c8f57a' .or. &
         trim(snrt_group_expected_source_approval_id) /= &
         'candidate_bounded_source_contract_2026-11-02' .or. &
         trim(snrt_group_expected_source_status) /= snrt_spectral_status_candidate .or. &
         trim(snrt_group_expected_fraction_semantics) /= 'escaped') return

    opt_in = ''
    opt_in_length = 0
    call get_environment_variable('SNRT_ALLOW_25G_AGN_DIAGNOSTIC', opt_in, &
         length=opt_in_length, status=opt_in_status)
    if (opt_in_status /= 0 .or. opt_in_length /= 1) return
    snrt_spectral_candidate_25g_diagnostic_requested = opt_in(1:1) == '1'
  end function snrt_spectral_candidate_25g_diagnostic_requested

  logical function snrt_spectral_candidate_25g_diagnostic_checkpoint_requested()
    character(len=8) :: opt_in
    integer :: opt_in_length, opt_in_status

    snrt_spectral_candidate_25g_diagnostic_checkpoint_requested = .false.
    if (.not. snrt_spectral_candidate_25g_diagnostic_requested()) return
    opt_in = ''
    opt_in_length = 0
    call get_environment_variable('SNRT_ALLOW_25G_AGN_DIAGNOSTIC_RESTART', opt_in, &
         length=opt_in_length, status=opt_in_status)
    if (opt_in_status /= 0 .or. opt_in_length /= 1) return
    snrt_spectral_candidate_25g_diagnostic_checkpoint_requested = opt_in(1:1) == '1'
  end function snrt_spectral_candidate_25g_diagnostic_checkpoint_requested

  logical function snrt_spectral_contract_execution_allowed()
    snrt_spectral_contract_execution_allowed = snrt_spectral_contract_runtime_allowed .or. &
         snrt_spectral_contract_diagnostic_allowed
  end function snrt_spectral_contract_execution_allowed

  subroutine snrt_spectral_contract_set_diagnostic_fixture_validated(validated)
    logical,intent(in)::validated
    snrt_spectral_contract_diagnostic_allowed=.false.
    if(.not.validated.or..not.snrt_spectral_contract_loaded)return
    if(.not.snrt_spectral_candidate_25g_diagnostic_requested())return
    if(trim(snrt_spectral_contract_status)/=snrt_spectral_status_candidate)return
    if(trim(snrt_spectral_contract_fraction_semantics)/='escaped')return
    if(trim(snrt_spectral_contract_group_set_id)/='snrt_agn25_joint_diag_20261102_v1')return
    snrt_spectral_contract_diagnostic_allowed=.true.
  end subroutine snrt_spectral_contract_set_diagnostic_fixture_validated

  logical function snrt_spectral_contract_checkpoint_identity_matches(source_id, &
       source_sha256, source_commit_binding, approval_id, edges_sha256, &
       interval_convention, fraction_semantics, contract_status)
    character(len=*), intent(in) :: source_id, source_sha256
    character(len=*), intent(in) :: source_commit_binding, approval_id
    character(len=*), intent(in) :: edges_sha256, interval_convention
    character(len=*), intent(in) :: fraction_semantics, contract_status

    snrt_spectral_contract_checkpoint_identity_matches = &
         snrt_spectral_contract_loaded .and. &
         snrt_spectral_contract_runtime_allowed .and. &
         trim(source_id) == trim(snrt_spectral_contract_source_id) .and. &
         trim(source_sha256) == trim(snrt_spectral_contract_source_sha256) .and. &
         trim(source_commit_binding) == &
            trim(snrt_spectral_contract_source_commit_binding) .and. &
         trim(approval_id) == trim(snrt_spectral_contract_approval_id) .and. &
         trim(edges_sha256) == trim(snrt_spectral_contract_group_edges_sha256) .and. &
         trim(interval_convention) == &
            trim(snrt_spectral_contract_interval_convention) .and. &
         trim(fraction_semantics) == &
            trim(snrt_spectral_contract_fraction_semantics) .and. &
         trim(contract_status) == trim(snrt_spectral_contract_status)
  end function snrt_spectral_contract_checkpoint_identity_matches

  function snrt_spectral_contract_error_name(ierr) result(name)
    integer, intent(in) :: ierr
    character(len=40) :: name

    select case (ierr)
    case (snrt_spectral_contract_ok)
       name = 'ok'
    case (snrt_spectral_contract_err_missing)
       name = 'missing_environment_path'
    case (snrt_spectral_contract_err_open)
       name = 'file_open_failed'
    case (snrt_spectral_contract_err_read)
       name = 'namelist_read_failed'
    case (snrt_spectral_contract_err_version)
       name = 'unsupported_contract_version'
    case (snrt_spectral_contract_err_identity)
       name = 'invalid_source_identity'
    case (snrt_spectral_contract_err_status)
       name = 'unsupported_contract_status'
    case (snrt_spectral_contract_err_edges)
       name = 'canonical_edges_mismatch'
    case (snrt_spectral_contract_err_values)
       name = 'spectral_values_invalid'
    case (snrt_spectral_contract_err_not_loaded)
       name = 'contract_not_loaded'
    case (snrt_spectral_contract_err_fraction_semantics)
       name = 'invalid_fraction_semantics'
    case default
       name = 'unknown_error'
    end select
  end function snrt_spectral_contract_error_name

end module snrt_spectral_contract
