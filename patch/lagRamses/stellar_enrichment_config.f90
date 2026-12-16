! Phase 0 configuration for the stellar enrichment contract.
!
! The number and ordering of physical elements are compile-time properties.
! Runtime namelist options only enable or disable already allocated fields and
! source channels.  This keeps RAMSES nvar, MPI buffers, and restart layouts
! stable.

module stellar_enrichment_config
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  integer, parameter :: stellar_dp = kind(1.0d0)

  ! Version of the HDF5 particle payload that carries the complete stellar
  ! release state.  Increment this only when the serialized state contract
  ! changes incompatibly; restore_hdf5 fails closed for unknown versions.
  integer, parameter :: stellar_hdf5_state_schema_version = 1

  ! Change only for a separately compiled field layout.  The production
  ! Paper-IIIb layout uses all eleven physical species.
  integer, parameter :: n_stellar_elements = 11
  integer, parameter :: elem_h  = 1
  integer, parameter :: elem_he = 2
  integer, parameter :: elem_c  = 3
  integer, parameter :: elem_n  = 4
  integer, parameter :: elem_o  = 5
  integer, parameter :: elem_ne = 6
  integer, parameter :: elem_mg = 7
  integer, parameter :: elem_si = 8
  integer, parameter :: elem_s  = 9
  integer, parameter :: elem_ca = 10
  integer, parameter :: elem_fe = 11

  integer, parameter :: n_stellar_channels = 5
  integer, parameter :: channel_wind = 1
  integer, parameter :: channel_agb   = 2
  integer, parameter :: channel_snii  = 3
  integer, parameter :: channel_snia  = 4
  integer, parameter :: channel_pisn  = 5

  integer, parameter, public :: stellar_imf_salpeter = 0
  integer, parameter, public :: stellar_imf_kroupa = 1
  integer, parameter, public :: stellar_imf_chabrier = 2
  integer, parameter, public :: stellar_imf_popiii = 3
  ! Append new IDs; ID 3 remains the historical Pop-III model.
  integer, parameter, public :: stellar_imf_miller_scalo = 4
  integer, parameter, public :: population_single_star_ssp = 0
  integer, parameter, public :: population_binary_ssp = 1
  ! Single-star ordinary histories plus a full-initial-mass empirical DTD.
  ! binary_fraction=0 means no resolved binary population, not zero Ia rate.
  integer, parameter, public :: population_effective_ssp = 2
  integer, parameter, public :: enrichment_namelist_err_missing = 1005
  integer, parameter, public :: yield_basis_per_star_cumulative = 0
  integer, parameter, public :: yield_basis_per_event_cumulative = 1
  integer, parameter, public :: yield_basis_ssp_cumulative = 2
  integer, parameter, public :: yield_basis_ssp_rate = 3
  character(len=64), save, public :: stellar_fate_policy = &
       'review_only_unresolved'
  character(len=128), save, public :: stellar_fate_map_sha256 = ''
  character(len=128), save, public :: stellar_fate_approval_id = ''
  ! Endpoint model selection is not a production approval or a missing-data
  ! override. All presets retain the same conservation checks.
  character(len=32), save :: high_mass_model = 'source_consistent'
  character(len=1024), save :: high_mass_history_file = ''
  character(len=64), save :: configured_radioactive_model = 'none'
  character(len=1024), save :: configured_radioactive_path = ''
  real(stellar_dp), save :: high_mass_max_remnant_adjust_fraction = 0.0_stellar_dp
  ! Build-bound production identity.  These values remain blank in a review
  ! build and may only be populated by the approved source-package promotion
  ! process.  Namelist strings alone must never create a production token.
  character(len=64), parameter, public :: compiled_fate_map_sha256 = ''
  character(len=128), parameter, public :: compiled_fate_approval_id = ''
  logical, parameter, public :: snii_source_node_fate_consumer_available = .false.

  ! This is a diagnostic mirror of the JSON F-P1 partition.  It records the
  ! initial stellar mass whose terminal fate is not yet physically resolved;
  ! it is never added to returned mass or deposited as feedback.  Promotion
  ! requires the sidecar audit to prove that these bounds match the map.
  integer, parameter, public :: n_unresolved_fate_intervals = 2
  real(stellar_dp), dimension(n_unresolved_fate_intervals), save, public :: &
       unresolved_fate_mass_min = (/0.8d0, 40.0d0/)
  real(stellar_dp), dimension(n_unresolved_fate_intervals), save, public :: &
       unresolved_fate_mass_max = (/1.0d0, 120.0d0/)

  real(stellar_dp), dimension(n_stellar_channels), save, public :: &
       configured_channel_mass_min = &
       (/0.8d0, 1.0d0, 8.0d0, 3.0d0, 140.0d0/)
  real(stellar_dp), dimension(n_stellar_channels), save, public :: &
       configured_channel_mass_max = &
       (/120.0d0, 8.0d0, 120.0d0, 8.0d0, 260.0d0/)
  logical, dimension(n_stellar_channels), save, public :: &
       channel_owns_terminal_remnant = (/ .false., .true., .true., .false., .false. /)
  ! WD reservoirs may only be funded by the channel that owns WD remnants.
  ! This is distinct from terminal-remnant ownership because SNII remnants are
  ! not white dwarfs.
  logical, dimension(n_stellar_channels), save, public :: &
       channel_owns_white_dwarf_reservoir = (/ .false., .true., .false., .false., .false. /)

  ! Runtime feedback implementation.  The channel-resolved path is the
  ! production default; legacy preserves the historical lagRamses behaviour
  ! for controlled reproduction of existing runs.
  character(len=32) :: stellar_feedback_mode = 'channel_resolved'
  integer :: default_imf_id = stellar_imf_chabrier
  integer :: population_model_id = population_single_star_ssp
  integer :: yield_source_basis_id = yield_basis_per_star_cumulative
  real(stellar_dp) :: configured_imf_mass_min = 0.08_stellar_dp
  real(stellar_dp) :: configured_imf_mass_max = 120.0_stellar_dp
  real(stellar_dp) :: configured_binary_fraction = 0.0_stellar_dp

  ! Namelist-controlled runtime switches.  The arrays remain allocated for
  ! every compile-time element regardless of these switches.
  logical :: active_element(n_stellar_elements) = .true.
  logical :: enable_wind = .true.
  logical :: enable_agb  = .true.
  logical :: enable_snii = .true.
  ! Type-Ia requires an explicit delay-time distribution.  A prompt SN table
  ! must not be interpreted as a Type-Ia history.
  logical :: enable_snia = .false.
  logical :: enable_pisn = .false.
  ! Historical prompt-table SNIa is an explicit comparison-only opt-in.
  logical :: legacy_prompt_snia_opt_in = .false.
  logical :: ccsn_remnant_feedback = .false.

contains

  subroutine set_enrichment_defaults()
    active_element = .true.
    enable_wind = .true.
    enable_agb  = .true.
    enable_snii = .true.
    enable_snia = .false.
    enable_pisn = .false.
    legacy_prompt_snia_opt_in = .false.
    ccsn_remnant_feedback = .false.
    stellar_feedback_mode = 'channel_resolved'
    default_imf_id = stellar_imf_chabrier
    population_model_id = population_single_star_ssp
    yield_source_basis_id = yield_basis_per_star_cumulative
    configured_imf_mass_min = 0.08_stellar_dp
    configured_imf_mass_max = 120.0_stellar_dp
    configured_binary_fraction = 0.0_stellar_dp
    stellar_fate_policy = 'review_only_unresolved'
    stellar_fate_map_sha256 = ''
    stellar_fate_approval_id = ''
    high_mass_model = 'source_consistent'
    high_mass_history_file = ''
    configured_radioactive_model = 'none'
    configured_radioactive_path = ''
    high_mass_max_remnant_adjust_fraction = 0.0_stellar_dp
    unresolved_fate_mass_min = (/0.8d0, 40.0d0/)
    unresolved_fate_mass_max = (/1.0d0, 120.0d0/)
    configured_channel_mass_min = &
         (/0.8d0, 1.0d0, 8.0d0, 3.0d0, 140.0d0/)
    configured_channel_mass_max = &
         (/120.0d0, 8.0d0, 120.0d0, 8.0d0, 260.0d0/)
    channel_owns_terminal_remnant = &
       (/ .false., .true., .true., .false., .false. /)
    channel_owns_white_dwarf_reservoir = &
         (/ .false., .true., .false., .false., .false. /)
  end subroutine set_enrichment_defaults

  subroutine read_enrichment_namelist(iunit, iostat_out)
    integer, intent(in) :: iunit
    integer, intent(out) :: iostat_out

    logical :: use_h, use_he, use_c, use_n, use_o, use_ne
    logical :: use_mg, use_si, use_s, use_ca, use_fe
    logical :: use_wind, use_agb, use_snii, use_snia, use_pisn
    logical :: allow_legacy_prompt_snia, use_ccsn_remnant
    character(len=32) :: feedback_mode
    character(len=32) :: population_model
    character(len=32) :: yield_source_basis
    character(len=32) :: parsed_feedback_mode
    character(len=32) :: high_mass_preset
    character(len=1024) :: high_mass_history_path
    character(len=64) :: radioactive_model
    character(len=1024) :: radioactive_companion_path
    real(stellar_dp) :: high_mass_remnant_adjust_max_fraction
    character(len=64) :: fate_policy
    character(len=128) :: fate_map_sha256, fate_approval_id
    integer :: imf_id, parsed_population_model_id, parsed_yield_source_basis_id
    real(stellar_dp) :: imf_mass_min_msun, imf_mass_max_msun, binary_fraction
    real(stellar_dp) :: channel_mass_min_msun(n_stellar_channels)
    real(stellar_dp) :: channel_mass_max_msun(n_stellar_channels)
    integer :: channel

    namelist /stellar_enrichment_params/ use_h, use_he, use_c, use_n, use_o, &
         use_ne, use_mg, use_si, use_s, use_ca, use_fe, use_wind, use_agb, &
         use_snii, use_snia, use_pisn, allow_legacy_prompt_snia, feedback_mode, imf_id, &
         population_model, yield_source_basis, imf_mass_min_msun, &
         imf_mass_max_msun, binary_fraction, channel_mass_min_msun, &
         channel_mass_max_msun, fate_policy, fate_map_sha256, fate_approval_id, &
         high_mass_preset, high_mass_remnant_adjust_max_fraction, high_mass_history_path, &
         radioactive_model, radioactive_companion_path, use_ccsn_remnant

    use_h  = active_element(elem_h)
    use_he = active_element(elem_he)
    use_c  = active_element(elem_c)
    use_n  = active_element(elem_n)
    use_o  = active_element(elem_o)
    use_ne = active_element(elem_ne)
    use_mg = active_element(elem_mg)
    use_si = active_element(elem_si)
    use_s  = active_element(elem_s)
    use_ca = active_element(elem_ca)
    use_fe = active_element(elem_fe)
    use_wind = enable_wind
    use_agb  = enable_agb
    use_snii = enable_snii
    use_snia = enable_snia
    use_pisn = enable_pisn
    ! Opt-in is a property of this namelist read, never an implicit carryover
    ! from a previous legacy comparison read.
    allow_legacy_prompt_snia = .false.
    feedback_mode = ''
    ! Omission selects the project default, not the previous namelist's IMF.
    imf_id = stellar_imf_chabrier
    population_model = ''
    yield_source_basis = ''
    imf_mass_min_msun = -1.0_stellar_dp
    imf_mass_max_msun = -1.0_stellar_dp
    binary_fraction = -1.0_stellar_dp
    channel_mass_min_msun = -1.0_stellar_dp
    channel_mass_max_msun = -1.0_stellar_dp
    parsed_feedback_mode = stellar_feedback_mode
    high_mass_preset = 'source_consistent'
    high_mass_history_path = ''
    radioactive_model = 'none'
    radioactive_companion_path = ''
    high_mass_remnant_adjust_max_fraction = 0.0_stellar_dp
    fate_policy = stellar_fate_policy
    fate_map_sha256 = stellar_fate_map_sha256
    fate_approval_id = stellar_fate_approval_id
    parsed_population_model_id = population_model_id
    parsed_yield_source_basis_id = yield_source_basis_id

    use_ccsn_remnant = ccsn_remnant_feedback
    read(iunit, nml=stellar_enrichment_params, iostat=iostat_out)
    if (iostat_out < 0) then
       iostat_out = enrichment_namelist_err_missing
       return
    end if
    if (iostat_out > 0) return

    call lowercase_ascii(radioactive_model)
    select case(trim(radioactive_model))
    case('none')
       if(len_trim(radioactive_companion_path)>0)then
          iostat_out=1013
          return
       endif
    case('lc18_al26_fe60_transparent_v1')
       if(len_trim(radioactive_companion_path)==0)then
          iostat_out=1013
          return
       endif
    case default
       iostat_out=1013
       return
    end select

    call lowercase_ascii(high_mass_preset)
    if (.not. valid_high_mass_choice(high_mass_preset, high_mass_remnant_adjust_max_fraction)) then
       iostat_out = 1012
       return
    end if

    call lowercase_ascii(feedback_mode)
    select case (trim(adjustl(feedback_mode)))
    case ('channel_resolved')
       parsed_feedback_mode = 'channel_resolved'
    case ('legacy')
       if(trim(radioactive_model)/='none'.or.use_ccsn_remnant)then
          iostat_out=1013
          return
       endif
       ! A legacy executable does not consume the new endpoint model. Do not
       ! silently accept a requested change and run the old physics instead.
       if (trim(high_mass_preset) /= 'source_consistent' .or. len_trim(high_mass_history_path)>0) then
          iostat_out = 1012
          return
       end if
       ! Legacy mode does not consume the population/yield-basis fields, but
       ! its element and channel switches still belong to this namelist.
       ! Commit them together only after the complete namelist read succeeds.
       call commit_runtime_switches(use_h, use_he, use_c, use_n, use_o, &
            use_ne, use_mg, use_si, use_s, use_ca, use_fe, use_wind, use_agb, &
            use_snii, use_snia, use_pisn)
       legacy_prompt_snia_opt_in = allow_legacy_prompt_snia
       stellar_feedback_mode = 'legacy'
       ccsn_remnant_feedback = .false.
       high_mass_model = high_mass_preset
       high_mass_history_file = ''
       configured_radioactive_model = 'none'
       configured_radioactive_path = ''
       high_mass_max_remnant_adjust_fraction = high_mass_remnant_adjust_max_fraction
       return
    case default
       iostat_out = 1001
       return
    end select

    call lowercase_ascii(yield_source_basis)
    select case (trim(adjustl(yield_source_basis)))
    case ('per_star_cumulative')
       parsed_yield_source_basis_id = yield_basis_per_star_cumulative
    case ('per_event_cumulative')
       parsed_yield_source_basis_id = yield_basis_per_event_cumulative
    case ('ssp_cumulative_per_initial_mass')
       parsed_yield_source_basis_id = yield_basis_ssp_cumulative
    case ('ssp_rate_per_initial_mass')
       parsed_yield_source_basis_id = yield_basis_ssp_rate
    case default
       iostat_out = 1006
       return
    end select

    if (imf_id < stellar_imf_salpeter .or. imf_id > stellar_imf_miller_scalo) then
       iostat_out = 1002
       return
    end if
    call lowercase_ascii(population_model)
    select case (trim(adjustl(population_model)))
    case ('single_star_ssp')
       parsed_population_model_id = population_single_star_ssp
    case ('binary_ssp')
       parsed_population_model_id = population_binary_ssp
    case ('effective_ssp')
       parsed_population_model_id = population_effective_ssp
    case default
       iostat_out = 1003
       return
    end select
    if (.not. ieee_is_finite(imf_mass_min_msun) .or. &
         .not. ieee_is_finite(imf_mass_max_msun) .or. &
         imf_mass_min_msun < 0.08_stellar_dp .or. &
         imf_mass_max_msun <= imf_mass_min_msun) then
       iostat_out = 1007
       return
    end if
    if (.not. ieee_is_finite(binary_fraction) .or. binary_fraction < 0.0_stellar_dp .or. &
         binary_fraction > 1.0_stellar_dp .or. &
         (parsed_population_model_id /= population_binary_ssp .and. &
          binary_fraction /= 0.0_stellar_dp) .or. &
         (parsed_population_model_id == population_binary_ssp .and. &
          binary_fraction <= 0.0_stellar_dp)) then
       iostat_out = 1008
       return
    end if
    do channel = 1, n_stellar_channels
       if (.not. ieee_is_finite(channel_mass_min_msun(channel)) .or. &
            .not. ieee_is_finite(channel_mass_max_msun(channel)) .or. &
            channel_mass_min_msun(channel) <= 0.0_stellar_dp .or. &
            channel_mass_max_msun(channel) <= channel_mass_min_msun(channel)) then
          iostat_out = 1004
          return
       end if
    end do
    do channel = channel_wind, channel_pisn
       if(channel==channel_snia)cycle
       if(channel==channel_pisn.and..not.use_pisn)cycle
       if ((channel == channel_wind .and. .not. use_wind) .or. &
            (channel == channel_agb .and. .not. use_agb) .or. &
            (channel == channel_snii .and. .not. use_snii)) cycle
       if (channel_mass_min_msun(channel) < imf_mass_min_msun .or. &
            channel_mass_max_msun(channel) > imf_mass_max_msun) then
          iostat_out = 1009
          return
       end if
    end do

    if (allow_legacy_prompt_snia) then
       iostat_out = 1010
       return
    end if
    call lowercase_ascii(fate_policy)
    select case (trim(adjustl(fate_policy)))
    case ('review_only_unresolved')
       if (len_trim(fate_map_sha256) > 0 .or. len_trim(fate_approval_id) > 0) then
          iostat_out = 1011
          return
       end if
    case ('approved_terminal_map_v1')
       if (.not. valid_sha256(fate_map_sha256) .or. &
            len_trim(fate_approval_id) == 0) then
          iostat_out = 1011
          return
       end if
    case ('user_selected_model_v1')
       ! Explicit user-model execution is distinct from a scientific approval.
       ! The runtime still has to validate and bind actual source-node data.
       if (len_trim(high_mass_history_path)==0 .or. &
            len_trim(fate_map_sha256)>0 .or. len_trim(fate_approval_id)>0) then
          iostat_out = 1011
          return
       end if
    case default
       iostat_out = 1011
       return
    end select
    if (len_trim(high_mass_history_path)>0 .and. trim(fate_policy)/='user_selected_model_v1') then
       iostat_out = 1011
       return
    end if
    if(trim(radioactive_model)/='none')then
       if(len_trim(high_mass_history_path)==0.or.trim(fate_policy)/='user_selected_model_v1')then
          iostat_out=1013
          return
       endif
    endif
    call commit_runtime_switches(use_h, use_he, use_c, use_n, use_o, use_ne, &
         use_mg, use_si, use_s, use_ca, use_fe, use_wind, use_agb, use_snii, &
         use_snia, use_pisn)
    legacy_prompt_snia_opt_in = .false.
    stellar_feedback_mode = parsed_feedback_mode
    ccsn_remnant_feedback = use_ccsn_remnant
    default_imf_id = imf_id
    population_model_id = parsed_population_model_id
    yield_source_basis_id = parsed_yield_source_basis_id
    configured_imf_mass_min = imf_mass_min_msun
    configured_imf_mass_max = imf_mass_max_msun
    configured_binary_fraction = binary_fraction
    configured_channel_mass_min = channel_mass_min_msun
    configured_channel_mass_max = channel_mass_max_msun
    stellar_fate_policy = trim(adjustl(fate_policy))
    stellar_fate_map_sha256 = trim(adjustl(fate_map_sha256))
    stellar_fate_approval_id = trim(adjustl(fate_approval_id))
    high_mass_model = trim(adjustl(high_mass_preset))
    high_mass_history_file = high_mass_history_path
    configured_radioactive_model = radioactive_model
    configured_radioactive_path = radioactive_companion_path
    high_mass_max_remnant_adjust_fraction = high_mass_remnant_adjust_max_fraction
  end subroutine read_enrichment_namelist

  logical function valid_high_mass_choice(preset, adjustment_limit)
    character(len=*), intent(in) :: preset
    real(stellar_dp), intent(in) :: adjustment_limit
    valid_high_mass_choice = .false.
    if (.not. ieee_is_finite(adjustment_limit)) return
    select case (trim(preset))
    case ('source_consistent', 'wind_only_collapse')
       valid_high_mass_choice = adjustment_limit == 0.0_stellar_dp
    case ('mixed_remnant')
       ! Fraction of INITIAL mass, not a relative change in a small remnant.
       ! No scientifically arbitrary correction limit is supplied by default.
       valid_high_mass_choice = adjustment_limit > 0.0_stellar_dp .and. adjustment_limit <= 1.0_stellar_dp
    end select
  end function valid_high_mass_choice

  subroutine commit_runtime_switches(use_h, use_he, use_c, use_n, use_o, &
       use_ne, use_mg, use_si, use_s, use_ca, use_fe, use_wind, use_agb, &
       use_snii, use_snia, use_pisn)
    logical, intent(in) :: use_h, use_he, use_c, use_n, use_o, use_ne
    logical, intent(in) :: use_mg, use_si, use_s, use_ca, use_fe
    logical, intent(in) :: use_wind, use_agb, use_snii, use_snia, use_pisn

    active_element(elem_h)  = use_h
    active_element(elem_he) = use_he
    active_element(elem_c)  = use_c
    active_element(elem_n)  = use_n
    active_element(elem_o)  = use_o
    active_element(elem_ne) = use_ne
    active_element(elem_mg) = use_mg
    active_element(elem_si) = use_si
    active_element(elem_s)  = use_s
    active_element(elem_ca) = use_ca
    active_element(elem_fe) = use_fe
    enable_wind = use_wind
    enable_agb  = use_agb
    enable_snii = use_snii
    enable_snia = use_snia
    enable_pisn = use_pisn
  end subroutine commit_runtime_switches

  logical function use_channel_resolved_feedback()
    use_channel_resolved_feedback = &
         trim(stellar_feedback_mode) == 'channel_resolved'
  end function use_channel_resolved_feedback

  logical function legacy_prompt_snia_allowed()
    legacy_prompt_snia_allowed = trim(stellar_feedback_mode) == 'legacy' .and. &
         legacy_prompt_snia_opt_in
  end function legacy_prompt_snia_allowed

  logical function production_source_model_supported()
    ! The generic SSP channels and the DTD caller have different population
    ! identities.  A binary SSP is valid only when the explicit SNIa path is
    ! enabled; a single-star SSP is valid only when it is not.  Both variants
    ! still require the same reviewed terminal-fate map and per-star yield
    ! basis.  This keeps the production gate closed for incomplete physics
    ! without making an approved binary SNIa contract structurally
    ! impossible to activate.
    production_source_model_supported = &
         use_channel_resolved_feedback() .and. &
         yield_source_basis_id == yield_basis_per_star_cumulative .and. &
         .not. enable_pisn .and. production_fate_policy_supported() .and. &
         ((population_model_id == population_single_star_ssp .and. &
           .not. enable_snia .and. configured_binary_fraction == 0.0_stellar_dp) .or. &
          (population_model_id == population_binary_ssp .and. &
           enable_snia .and. configured_binary_fraction > 0.0_stellar_dp))
  end function production_source_model_supported

  logical function user_source_model_requested()
    user_source_model_requested = use_channel_resolved_feedback() .and. &
         trim(stellar_fate_policy)=='user_selected_model_v1' .and. len_trim(high_mass_history_file)>0 .and. &
         yield_source_basis_id==yield_basis_per_star_cumulative .and. &
         enable_wind .and. enable_snii .and. &
         ((population_model_id==population_single_star_ssp.and.configured_binary_fraction==0d0.and..not.enable_snia) .or. &
          (population_model_id==population_binary_ssp.and.configured_binary_fraction>0d0.and.enable_snia.and.enable_agb).or. &
          (population_model_id==population_effective_ssp.and.configured_binary_fraction==0d0.and.enable_snia.and.enable_agb))
    ! The binary branch is an explicitly declared effective SSP. Its SNIa
    ! handoff and yield history must match the same IMF/population/fraction.
    ! Only ordinary AGB remnants may fund SNIa; not NS/BH high-mass remnants.
    if(enable_snia.and.population_model_id/=population_effective_ssp) &
         user_source_model_requested=user_source_model_requested.and. &
         configured_channel_mass_max(channel_agb)<=8d0
  end function user_source_model_requested

  logical function production_fate_policy_supported()
    ! F-P1 is deliberately fail-closed until a reviewed, complete terminal
    ! fate map and its immutable source package are promoted together.  The
    ! current interval map records the 0.8--1 and 40--120 Msun seams as
    ! unresolved; it is evidence, not a production admission token.
    production_fate_policy_supported = &
         trim(stellar_fate_policy) == 'approved_terminal_map_v1' .and. &
         valid_sha256(stellar_fate_map_sha256) .and. &
         valid_sha256(compiled_fate_map_sha256) .and. &
         trim(stellar_fate_map_sha256) == trim(compiled_fate_map_sha256) .and. &
         len_trim(stellar_fate_approval_id) > 0 .and. &
         len_trim(compiled_fate_approval_id) > 0 .and. &
         trim(stellar_fate_approval_id) == trim(compiled_fate_approval_id)
  end function production_fate_policy_supported

  logical function valid_sha256(value)
    character(len=*), intent(in) :: value
    integer :: i, code
    character :: digit

    valid_sha256 = len_trim(value) == 64
    if(.not.valid_sha256)return
    do i=1,64
       digit=value(i:i)
       code=iachar(digit)
       if(.not.((code>=iachar('0') .and. code<=iachar('9')) .or. &
            (code>=iachar('a') .and. code<=iachar('f')) .or. &
            (code>=iachar('A') .and. code<=iachar('F'))))then
          valid_sha256=.false.
          return
       endif
    end do
  end function valid_sha256

  function yield_source_basis_name() result(name)
    character(len=32) :: name

    select case (yield_source_basis_id)
    case (yield_basis_per_star_cumulative)
       name = 'per_star_cumulative'
    case (yield_basis_per_event_cumulative)
       name = 'per_event_cumulative'
    case (yield_basis_ssp_cumulative)
       name = 'ssp_cumulative_per_initial_mass'
    case (yield_basis_ssp_rate)
       name = 'ssp_rate_per_initial_mass'
    case default
       name = 'invalid'
    end select
  end function yield_source_basis_name

  subroutine lowercase_ascii(value)
    character(len=*), intent(inout) :: value
    integer :: i, code

    do i = 1, len_trim(value)
       code = iachar(value(i:i))
       if (code >= iachar('A') .and. code <= iachar('Z')) then
          value(i:i) = achar(code + iachar('a') - iachar('A'))
       end if
    end do
  end subroutine lowercase_ascii

end module stellar_enrichment_config
