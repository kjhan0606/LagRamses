! Phase 0 top-level stellar source driver.
!
! The caller supplies the physically appropriate initial-mass interval for
! each channel.  This is intentional: AGB, SNII, SNIa, and PISN do not share
! the same progenitor or binary normalization.  The driver combines only
! already-differenced timestep sources and does not perform cell deposition.

module stellar_enrichment_driver
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use stellar_enrichment_config, only: stellar_dp, n_stellar_channels, &
       channel_wind, channel_agb, channel_snii, channel_snia, channel_pisn, &
       enable_wind, enable_agb, enable_snii, enable_snia, enable_pisn, &
       channel_owns_terminal_remnant, unresolved_fate_mass_min, unresolved_fate_mass_max
  use stellar_enrichment_contract, only: stellar_population_t, &
       stellar_cumulative_t, stellar_source_t, clear_cumulative, clear_source
  use stellar_yield_tables, only: stellar_yield_table_t
  use stellar_source_increment, only: integrate_ssp_channel_increment, &
       source_increment_ok
  use stellar_ssp_sources, only: integrate_ssp_channel, ssp_source_ok, ccsn_event_t
  use stellar_snia_population_contract, only: snia_population_realization_t, evaluate_snia_interval_events
  use stellar_population_ledger, only: stellar_population_ledger_t, &
       clear_population_ledger, finalize_population_ledger, population_ledger_ok, compute_unresolved_mass_bucket
  implicit none

  private
  integer, parameter, public :: enrichment_driver_ok = 0
  integer, parameter, public :: enrichment_driver_err_argument = 1
  integer, parameter, public :: enrichment_driver_err_channel = 2
  integer, parameter, public :: enrichment_driver_err_source = 3
  integer, parameter, public :: enrichment_driver_err_unsupported = 4
  integer, parameter, public :: enrichment_driver_err_ledger = 8

  public :: compute_stellar_source_increment
  public :: compute_stellar_cumulative
  public :: check_agb_wd_causality

contains

  subroutine check_agb_wd_causality(table,population,dtd,debit_per_event,previous_age,age, &
       mass_min,mass_max,n_bins,ierr)
    ! With stepwise WD formation the worst budget occurs immediately BEFORE
    ! a formation event or at the interval end. Check those times so a large
    ! hydro timestep cannot borrow future WDs for earlier DTD events. The
    ! existing strict shortfall policy is retained: no rate clipping/delay.
    type(stellar_yield_table_t),intent(in)::table
    type(stellar_population_t),intent(in)::population
    type(snia_population_realization_t),intent(in)::dtd
    real(stellar_dp),intent(in)::debit_per_event,previous_age,age,mass_min,mass_max
    integer,intent(in)::n_bins
    integer,intent(out)::ierr
    type(stellar_cumulative_t)::agb
    type(stellar_yield_table_t)::co_inventory
    real(stellar_dp)::t,events
    integer::i,j,row,status,n
    ierr=enrichment_driver_ok
    if(.not.allocated(table%agb_terminal_row))return
    if(.not.all(ieee_is_finite([previous_age,age,debit_per_event])).or. &
         previous_age<0.or.age<previous_age.or.debit_per_event<=0)then
       ierr=enrichment_driver_err_argument
       return
    endif
    if(age<=dtd%minimum_delay_gyr)return
    co_inventory=table
    co_inventory%co_wd_inventory_only=.true.
    n=size(table%agb_terminal_row)
    do i=1,n+1
       t=age
       if(i<=n)then
          row=table%agb_terminal_row(i);t=table%age_gyr(row)
          if(t<=previous_age.or.t>age.or.t<=dtd%minimum_delay_gyr)cycle
          ! Duplicate ages across masses/Z need only one check.
          do j=1,i-1
             if(table%age_gyr(table%agb_terminal_row(j))==t)exit
          enddo
          if(j<i)cycle
          t=nearest(t,-1d0)
       endif
       call integrate_ssp_channel(co_inventory,population,channel_agb,t,mass_min,mass_max,n_bins,agb,status)
       if(status/=ssp_source_ok)then
          ierr=enrichment_driver_err_source
          return
       endif
       call evaluate_snia_interval_events(dtd,population%initial_mass,0d0,t,1d0,events,status)
       if(status/=0)then
          ierr=enrichment_driver_err_source
          return
       endif
       if(events*debit_per_event>agb%remnant_mass+1d-10*population%initial_mass)then
          ierr=enrichment_driver_err_ledger
          return
       endif
    enddo
  end subroutine check_agb_wd_causality

  subroutine compute_stellar_source_increment(table, population, &
       previous_age_gyr, current_age_gyr, &
       channel_mass_min, channel_mass_max, n_mass_bins, source, ierr, ledger, ccsn_events)
    type(stellar_yield_table_t), intent(in) :: table
    type(stellar_population_t), intent(in) :: population
    real(stellar_dp), intent(in) :: previous_age_gyr, current_age_gyr
    real(stellar_dp), intent(in) :: channel_mass_min(n_stellar_channels)
    real(stellar_dp), intent(in) :: channel_mass_max(n_stellar_channels)
    integer, intent(in) :: n_mass_bins
    type(stellar_source_t), intent(out) :: source
    integer, intent(out) :: ierr
    type(stellar_population_ledger_t), intent(out), optional :: ledger
    type(ccsn_event_t), allocatable, intent(out), optional :: ccsn_events(:)

    type(stellar_source_t) :: channel_source
    type(ccsn_event_t), allocatable :: events(:)
    type(stellar_cumulative_t) :: current_states(n_stellar_channels)
    type(stellar_population_ledger_t) :: evaluated_ledger
    logical :: channel_enabled(n_stellar_channels)
    integer :: channel, source_ierr, ledger_ierr

    call clear_source(source)
    call clear_population_ledger(evaluated_ledger)
    if (present(ledger)) call clear_population_ledger(ledger)
    channel_enabled = .false.
    do channel = 1, n_stellar_channels
       call clear_cumulative(current_states(channel))
    end do
    ierr = enrichment_driver_ok

    if (.not. ieee_is_finite(previous_age_gyr) .or. &
         .not. ieee_is_finite(current_age_gyr) .or. &
         previous_age_gyr < 0.0_stellar_dp .or. &
         current_age_gyr < previous_age_gyr .or. &
         n_mass_bins <= 0) then
       ierr = enrichment_driver_err_argument
       return
    end if

    do channel = 1, n_stellar_channels
       if (.not. channel_is_enabled(channel)) cycle
       if (channel == channel_snia) then
          ! SNIa is evaluated by the runtime DTD caller after this generic
          ! SSP ledger is built.  Keeping it out here prevents the generic
          ! IMF-only integrator from treating a prompt table as a DTD.
          cycle
       else if (channel == channel_pisn.and.(.not.table%high_mass_ready.or.table%high_mass_version<4)) then
          ! Only v4 admits a validated source-node pair-instability map.
          ierr = enrichment_driver_err_unsupported
          return
       else if (channel == channel_snii .and. &
            channel_mass_max(channel) > 40.0_stellar_dp .and. &
            .not. table%high_mass_ready) then
          ! The canonical table has no source-node outcome axis.  Never let a
          ! widened candidate window turn unresolved high-mass rows into SNII.
          ierr = enrichment_driver_err_unsupported
          return
       end if
       if (.not. ieee_is_finite(channel_mass_min(channel)) .or. &
            .not. ieee_is_finite(channel_mass_max(channel)) .or. &
            channel_mass_min(channel) <= 0.0_stellar_dp .or. &
            channel_mass_max(channel) <= channel_mass_min(channel)) then
          ierr = enrichment_driver_err_channel
          return
       end if

       if(channel==channel_snii.and.present(ccsn_events))then
          call integrate_ssp_channel_increment(table,population,channel, &
               previous_age_gyr,current_age_gyr,channel_mass_min(channel),channel_mass_max(channel), &
               n_mass_bins,channel_source,source_ierr,current_states(channel),ccsn_events=events)
       else
          call integrate_ssp_channel_increment(table,population,channel, &
               previous_age_gyr,current_age_gyr,channel_mass_min(channel),channel_mass_max(channel), &
               n_mass_bins,channel_source,source_ierr,current_states(channel))
       endif
       if (source_ierr /= source_increment_ok) then
          ierr = enrichment_driver_err_source
          return
       end if
       channel_enabled(channel) = .true.
       call add_source(source, channel_source)
    end do

    call finalize_population_ledger(population, current_states, channel_enabled, &
         channel_owns_terminal_remnant, 1.0e-10_stellar_dp, evaluated_ledger, &
         ledger_ierr)
    if (ledger_ierr /= population_ledger_ok) then
       call clear_source(source)
       ierr = enrichment_driver_err_ledger
       return
    end if
    if (present(ledger)) ledger = evaluated_ledger
    if(present(ledger))call update_resolved_bucket(table,population,channel_mass_min,channel_mass_max,ledger)
    if(present(ccsn_events))then
       if(.not.allocated(events))allocate(events(0))
       call move_alloc(events,ccsn_events)
    endif
  end subroutine compute_stellar_source_increment

  subroutine compute_stellar_cumulative(table, population, age_gyr, &
       channel_mass_min, channel_mass_max, n_mass_bins, channel_states, &
       ledger, ierr)
    type(stellar_yield_table_t), intent(in) :: table
    type(stellar_population_t), intent(in) :: population
    real(stellar_dp), intent(in) :: age_gyr
    real(stellar_dp), intent(in) :: channel_mass_min(n_stellar_channels)
    real(stellar_dp), intent(in) :: channel_mass_max(n_stellar_channels)
    integer, intent(in) :: n_mass_bins
    type(stellar_cumulative_t), intent(out) :: channel_states(n_stellar_channels)
    type(stellar_population_ledger_t), intent(out) :: ledger
    integer, intent(out) :: ierr

    logical :: channel_enabled(n_stellar_channels)
    integer :: channel, ssp_ierr, ledger_ierr

    ierr = enrichment_driver_ok
    channel_enabled = .false.
    call clear_population_ledger(ledger)
    do channel = 1, n_stellar_channels
       call clear_cumulative(channel_states(channel))
    end do

    if (.not. ieee_is_finite(age_gyr) .or. age_gyr < 0.0_stellar_dp .or. &
         n_mass_bins <= 0) then
       ierr = enrichment_driver_err_argument
       call finalize_population_ledger(population, channel_states, &
            channel_enabled, channel_owns_terminal_remnant, 1.0e-10_stellar_dp, &
            ledger, ledger_ierr)
       return
    end if

    do channel = 1, n_stellar_channels
       if (.not. channel_is_enabled(channel)) cycle
       if (channel == channel_snia) then
          ! See compute_stellar_source_increment: the runtime owns the DTD
          ! convolution and applies the SNIa ledger transaction separately.
          cycle
       else if (channel == channel_pisn.and.(.not.table%high_mass_ready.or.table%high_mass_version<4)) then
          ierr = enrichment_driver_err_unsupported
          return
       else if (channel == channel_snii .and. &
            channel_mass_max(channel) > 40.0_stellar_dp .and. &
            .not. table%high_mass_ready) then
          ierr = enrichment_driver_err_unsupported
          return
       end if
       if (.not. ieee_is_finite(channel_mass_min(channel)) .or. &
            .not. ieee_is_finite(channel_mass_max(channel)) .or. &
            channel_mass_min(channel) <= 0.0_stellar_dp .or. &
            channel_mass_max(channel) <= channel_mass_min(channel)) then
          ierr = enrichment_driver_err_channel
          return
       end if

       call integrate_ssp_channel(table, population, channel, age_gyr, &
            channel_mass_min(channel), channel_mass_max(channel), n_mass_bins, &
            channel_states(channel), ssp_ierr)
       if (ssp_ierr /= ssp_source_ok) then
          ierr = enrichment_driver_err_source
          return
       end if
       channel_enabled(channel) = .true.
    end do

    call finalize_population_ledger(population, channel_states, channel_enabled, &
         channel_owns_terminal_remnant, 1.0e-10_stellar_dp, ledger, ledger_ierr)
    if (ledger_ierr /= population_ledger_ok) then
       ierr = enrichment_driver_err_ledger
    end if
    if(ierr==0)call update_resolved_bucket(table,population,channel_mass_min,channel_mass_max,ledger)
  end subroutine compute_stellar_cumulative

  subroutine update_resolved_bucket(table,population,lower,upper,ledger)
    type(stellar_yield_table_t),intent(in)::table
    type(stellar_population_t),intent(in)::population
    real(stellar_dp),intent(in)::lower(:),upper(:)
    type(stellar_population_ledger_t),intent(inout)::ledger
    integer::status
    if(.not.table%high_mass_ready.or..not.enable_wind.or..not.enable_snii)return
    if(table%high_mass_version==5)then
       if(.not.enable_agb.or..not.enable_pisn)return
       if(any(lower([channel_wind,channel_agb,channel_snii,channel_pisn])>minval(table%hm_mass)))return
       if(any(upper([channel_wind,channel_agb,channel_snii,channel_pisn])< &
            min(maxval(table%hm_mass),population%imf_mass_max)))return
       ! Coverage of the declared mixed model, not a scientific matched-SSP
       ! claim. Below-grid mass remains explicitly unresolved, never removed
       ! from the IMF denominator or reassigned to the first source node.
       call compute_unresolved_mass_bucket(population,[population%imf_mass_min], &
            [minval(table%hm_mass)],1,ledger%unresolved_initial_mass_fraction, &
            ledger%unresolved_initial_mass,status)
       return
    endif
    if(max(lower(channel_wind),lower(channel_snii))>max(40d0,population%imf_mass_min))return
    if(table%high_mass_version==4)then
       if(.not.enable_pisn)return
       if(min(upper(channel_wind),upper(channel_snii),upper(channel_pisn))< &
            min(maxval(table%hm_mass),population%imf_mass_max))return
    else
       if(min(upper(channel_wind),upper(channel_snii))<min(120d0,population%imf_mass_max))return
    endif
    ! Only the high-mass seam is accounted for by this selected model. Keep
    ! the independent low-mass lifetime seam in the diagnostic, unchanged.
    call compute_unresolved_mass_bucket(population,unresolved_fate_mass_min(:1), &
         unresolved_fate_mass_max(:1),1,ledger%unresolved_initial_mass_fraction, &
         ledger%unresolved_initial_mass,status)
  end subroutine update_resolved_bucket

  logical function channel_is_enabled(channel)
    integer, intent(in) :: channel

    select case (channel)
    case (channel_wind)
       channel_is_enabled = enable_wind
    case (channel_agb)
       channel_is_enabled = enable_agb
    case (channel_snii)
       channel_is_enabled = enable_snii
    case (channel_snia)
       channel_is_enabled = enable_snia
    case (channel_pisn)
       channel_is_enabled = enable_pisn
    case default
       channel_is_enabled = .false.
    end select
  end function channel_is_enabled

  subroutine add_source(total, component)
    type(stellar_source_t), intent(inout) :: total
    type(stellar_source_t), intent(in) :: component

    total%ejected_mass = total%ejected_mass + component%ejected_mass
    total%dust_species=total%dust_species+component%dust_species
    total%channel_condensed_mass=total%channel_condensed_mass+component%channel_condensed_mass
    total%net_yield = total%net_yield + component%net_yield
    total%returned_mass = total%returned_mass + component%returned_mass
    total%energy = total%energy + component%energy
    total%momentum = total%momentum + component%momentum
    total%channel_returned_mass = total%channel_returned_mass + &
         component%channel_returned_mass
    total%channel_energy = total%channel_energy + component%channel_energy
    total%channel_momentum = total%channel_momentum + &
         component%channel_momentum
    total%channel_ejected_mass = total%channel_ejected_mass + &
         component%channel_ejected_mass
    total%channel_net_yield = total%channel_net_yield + &
         component%channel_net_yield
  end subroutine add_source

end module stellar_enrichment_driver
