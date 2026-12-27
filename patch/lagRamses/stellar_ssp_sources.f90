! Phase 0 SSP source integrator.
!
! A table row describes one initial star.  This module integrates those rows
! over the IMF to obtain cumulative source quantities for one star particle,
! which is treated as a single-age stellar population.  It deliberately does
! not deposit into AMR cells and does not infer a Type-Ia DTD from a prompt
! SN table.

module stellar_ssp_sources
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use stellar_enrichment_config, only: stellar_dp, n_stellar_elements, &
       n_stellar_channels, channel_snii, yield_basis_per_star_cumulative, stellar_imf_miller_scalo
  use stellar_enrichment_contract, only: stellar_population_t, &
       stellar_cumulative_t, clear_cumulative
  use stellar_yield_tables, only: stellar_yield_table_t,high_mass_source_node, &
       uses_lc18_set_r_cutoff,lc18_set_r_cutoff_mass
  use stellar_yield_interpolation, only: source_metallicity_bracket
  use stellar_yield_provider, only: evaluate_channel_cumulative, provider_ok
  implicit none

  private

  ! These values match the legacy C IMF enumeration.
  integer, parameter, public :: imf_salpeter = 0
  integer, parameter, public :: imf_kroupa = 1
  integer, parameter, public :: imf_chabrier = 2
  integer, parameter, public :: imf_popiii = 3

  integer, parameter, public :: ssp_source_ok = 0
  integer, parameter, public :: imf_miller_scalo = stellar_imf_miller_scalo
  integer, parameter, public :: ssp_source_err_argument = 1
  integer, parameter, public :: ssp_source_err_imf = 2
  integer, parameter, public :: ssp_source_err_provider = 3
  integer, parameter, public :: ssp_source_err_nonfinite = 4
  integer, parameter, public :: ssp_source_err_basis = 5

  ! A terminal knot can represent a fractional expected event in an SSP.
  ! Keep explosion energy per progenitor separate from the IMF/Z weight so
  ! the caller can apply a nonlinear remnant law to each event before summing.
  type, public :: ccsn_event_t
     real(stellar_dp) :: age_gyr
     real(stellar_dp) :: energy_erg
     real(stellar_dp) :: expected_count
  end type ccsn_event_t

  real(stellar_dp), parameter :: chabrier_high_amplitude = &
       exp(-(log10(1.0_stellar_dp)-log10(0.079_stellar_dp))**2 / &
       (2.0_stellar_dp*0.69_stellar_dp**2))

  public :: integrate_ssp_channel
  public :: calculate_imf_normalization
  public :: calculate_imf_mass_fraction
  public :: evaluate_imf
  public :: build_source_mass_edges
  public :: mixed_source_weights

contains

  subroutine integrate_ssp_channel(table, population, channel_id, age_gyr, &
       mass_min, mass_max, n_mass_bins, state, ierr, previous_age_gyr, ccsn_events)
    type(stellar_yield_table_t), intent(in) :: table
    type(stellar_population_t), intent(in) :: population
    integer, intent(in) :: channel_id, n_mass_bins
    real(stellar_dp), intent(in) :: age_gyr, mass_min, mass_max
    type(stellar_cumulative_t), intent(out) :: state
    integer, intent(out) :: ierr
    ! The optional pair requests source-resolved CCSN events in
    ! (previous_age_gyr, age_gyr] from a validated mixed-v5 fate history.
    real(stellar_dp), intent(in), optional :: previous_age_gyr
    type(ccsn_event_t), allocatable, intent(out), optional :: ccsn_events(:)

    real(stellar_dp) :: imf_norm, log_min, log_max, dlog_mass
    real(stellar_dp) :: log_mass, mass, dm, n_stars
    real(stellar_dp) :: star_weight
    real(stellar_dp), allocatable :: edges(:),node_weights(:)
    real(stellar_dp)::zl,zh,wz,zw
    real(stellar_dp) :: left, right, fraction
    type(stellar_cumulative_t) :: star_state
    type(ccsn_event_t), allocatable :: events(:)
    integer :: bin, provider_ierr, count_bins, n_events

    call clear_cumulative(state)
    ierr = ssp_source_ok

    if (.not. ieee_is_finite(population%initial_mass) .or. &
         .not. ieee_is_finite(population%birth_metallicity) .or. &
         .not. ieee_is_finite(population%imf_mass_min) .or. &
         .not. ieee_is_finite(population%imf_mass_max) .or. &
         .not. ieee_is_finite(age_gyr) .or. &
         population%initial_mass <= 0.0_stellar_dp .or. age_gyr < 0.0_stellar_dp .or. &
         mass_min <= 0.0_stellar_dp .or. mass_max <= mass_min .or. &
         population%imf_mass_min <= 0.0_stellar_dp .or. &
         population%imf_mass_max <= population%imf_mass_min .or. &
         mass_min < population%imf_mass_min .or. &
         mass_max > population%imf_mass_max .or. &
         n_mass_bins <= 0 .or. channel_id < 1 .or. &
         channel_id > n_stellar_channels) then
       ierr = ssp_source_err_argument
       return
    end if
    if (population%yield_basis_id /= yield_basis_per_star_cumulative) then
       ierr = ssp_source_err_basis
       return
    end if

    if(present(previous_age_gyr).neqv.present(ccsn_events))then
       ierr=ssp_source_err_argument;return
    endif
    if(present(ccsn_events))then
       if(.not.table%high_mass_ready.or.table%high_mass_version/=5.or.channel_id/=channel_snii.or. &
            .not.ieee_is_finite(previous_age_gyr).or.previous_age_gyr<0d0.or.previous_age_gyr>age_gyr)then
          ierr=ssp_source_err_argument;return
       endif
       allocate(events(count(table%hm_fate==1.and.table%hm_terminal_channel==channel_snii)))
       n_events=0
    endif

    if(table%high_mass_ready.and.table%high_mass_version==5)then
       if(mass_min/=2d0.or.mass_max/=600d0)then
          ierr=ssp_source_err_argument;return
       endif
       call mixed_source_weights(table,population,n_mass_bins,node_weights,provider_ierr)
       if(provider_ierr/=0)then
          ierr=ssp_source_err_imf;return
       endif
       call source_metallicity_bracket(table%hm_z,population%birth_metallicity,zl,zh,wz,provider_ierr)
       if(provider_ierr/=0)then
          ierr=ssp_source_err_provider;return
       endif
       do bin=1,size(node_weights)
          zw=0
          if(table%hm_z(bin)==zl)then
             zw=1-wz
          else if(table%hm_z(bin)==zh)then
             zw=wz
          endif
          star_weight=population%initial_mass*zw*node_weights(bin)
          if(star_weight==0)cycle
          call evaluate_channel_cumulative(table,channel_id,table%hm_mass(bin),table%hm_z(bin), &
               age_gyr,star_state,provider_ierr)
          if(provider_ierr/=0)then
             ierr=ssp_source_err_provider;return
          endif
          state%dust_species=state%dust_species+star_weight*star_state%dust_species
          state%ejected_mass=state%ejected_mass+star_weight*star_state%ejected_mass
          state%net_yield=state%net_yield+star_weight*star_state%net_yield
          state%returned_mass=state%returned_mass+star_weight*star_state%returned_mass
          state%remnant_mass=state%remnant_mass+star_weight*star_state%remnant_mass
          state%energy=state%energy+star_weight*star_state%energy
          state%momentum=state%momentum+star_weight*star_state%momentum
          if(present(ccsn_events))then
             if(table%hm_fate(bin)/=1.or.table%hm_terminal_channel(bin)/=channel_snii)cycle
             if(table%hm_age(bin)<=previous_age_gyr.or.table%hm_age(bin)>age_gyr)cycle
             if(.not.ieee_is_finite(star_state%energy).or.star_state%energy<=0d0)then
                ierr=ssp_source_err_provider;return
             endif
             n_events=n_events+1
             events(n_events)=ccsn_event_t(table%hm_age(bin),star_state%energy,star_weight)
          endif
       enddo
       state%channel_returned_mass(channel_id)=state%returned_mass
       state%channel_energy(channel_id)=state%energy
       state%channel_momentum(channel_id,:)=state%momentum
       state%channel_ejected_mass(channel_id,:)=state%ejected_mass
       state%channel_net_yield(channel_id,:)=state%net_yield
       if(.not.cumulative_values_finite(state))then
          ierr=ssp_source_err_nonfinite;return
       endif
       if(present(ccsn_events))ccsn_events=events(:n_events)
       return
    endif

    call calculate_imf_normalization(population%imf_id, &
         population%imf_mass_min, population%imf_mass_max, imf_norm, &
         provider_ierr)
    if (provider_ierr /= 0) then
       ierr = ssp_source_err_imf
       return
    end if

    log_min = log10(mass_min)
    log_max = log10(mass_max)
    dlog_mass = (log_max - log_min) / real(n_mass_bins, stellar_dp)

    count_bins=n_mass_bins
    if(table%high_mass_ready)then
       call build_source_mass_edges(table,population,n_mass_bins,edges,provider_ierr)
       if(provider_ierr/=0)then
          ierr=ssp_source_err_imf;return
       endif
       count_bins=size(edges)-1
    endif

    do bin = 1, count_bins
       log_mass = log_min + (real(bin, stellar_dp) - 0.5_stellar_dp) * dlog_mass
       mass = 10.0_stellar_dp ** log_mass
       dm = mass * log(10.0_stellar_dp) * dlog_mass
      n_stars = population%initial_mass * imf_norm * &
            evaluate_imf(mass, population%imf_id) * dm
       if(table%high_mass_ready)then
          left=max(mass_min,edges(bin));right=min(mass_max,edges(bin+1))
          if(right<=left)cycle
          mass=sqrt(left*right)
          call calculate_imf_mass_fraction(population%imf_id,population%imf_mass_min, &
               population%imf_mass_max,left,right,fraction,provider_ierr)
          if(provider_ierr/=0)then
             ierr=ssp_source_err_imf
             return
          endif
          n_stars=population%initial_mass*fraction/mass
       endif
       if (n_stars <= 0.0_stellar_dp) cycle

       call evaluate_channel_cumulative(table, channel_id, mass, &
            population%birth_metallicity, age_gyr, star_state, provider_ierr)
       if (provider_ierr /= provider_ok) then
          if(table%high_mass_ready)write(*,'(A,2I5,3ES24.16)') &
               'High-mass source query rejected (channel,status,M,Z,age): ', &
               channel_id,provider_ierr,mass,population%birth_metallicity,age_gyr
          ierr = ssp_source_err_provider
          return
       end if

       star_weight = n_stars
       state%dust_species=state%dust_species+star_weight*star_state%dust_species
       state%ejected_mass = state%ejected_mass + &
            star_weight * star_state%ejected_mass
       state%net_yield = state%net_yield + star_weight * star_state%net_yield
       state%returned_mass = state%returned_mass + &
            star_weight * star_state%returned_mass
       state%remnant_mass = state%remnant_mass + &
            star_weight * star_state%remnant_mass
       state%energy = state%energy + star_weight * star_state%energy
       state%momentum = state%momentum + star_weight * star_state%momentum
       state%channel_returned_mass = state%channel_returned_mass + &
            star_weight * star_state%channel_returned_mass
       state%channel_energy = state%channel_energy + &
            star_weight * star_state%channel_energy
       state%channel_momentum = state%channel_momentum + &
            star_weight * star_state%channel_momentum
       state%channel_ejected_mass = state%channel_ejected_mass + &
            star_weight * star_state%channel_ejected_mass
       state%channel_net_yield = state%channel_net_yield + &
            star_weight * star_state%channel_net_yield
    end do

    if (.not. cumulative_values_finite(state)) then
       call clear_cumulative(state)
       ierr = ssp_source_err_nonfinite
       return
    end if

    ! Remnant contributions remain channel-local here.  The population ledger
    ! owns the single terminal-remnant decision after all channels are known.
  end subroutine integrate_ssp_channel

  subroutine build_source_mass_edges(table,population,n_mass_bins,edges,ierr)
    ! Shared source-cell partition for feedback AND matched radiation.
    type(stellar_yield_table_t),intent(in)::table
    type(stellar_population_t),intent(in)::population
    integer,intent(in)::n_mass_bins
    real(stellar_dp),allocatable,intent(out)::edges(:)
    integer,intent(out)::ierr
    integer::extra,i,j,row,other,count_edges
    real(stellar_dp)::right,swap
    logical::strict_cutoff
    ierr=1
    if(.not.table%high_mass_ready.or..not.allocated(table%hm_mass))return
    if(n_mass_bins<1.or.population%imf_mass_min<=0.or. &
         population%imf_mass_max<=population%imf_mass_min)return
       ! Common IMF cells for every channel prevent wind/remnant quadrature
       ! mismatch. Split at the seam and at every source-node cell boundary.
       extra=0
       if(allocated(table%agb_terminal_row))extra=size(table%agb_terminal_row)
       allocate(edges(n_mass_bins+size(table%hm_mass)+extra+4))
       do i=0,n_mass_bins
          edges(i+1)=population%imf_mass_min*(population%imf_mass_max/population%imf_mass_min)** &
               (real(i,stellar_dp)/n_mass_bins)
       enddo
       edges(1)=population%imf_mass_min;edges(n_mass_bins+1)=population%imf_mass_max
       count_edges=n_mass_bins+1
       count_edges=count_edges+1;edges(count_edges)=40
       count_edges=count_edges+1;edges(count_edges)=minval(table%hm_mass)
       strict_cutoff=uses_lc18_set_r_cutoff(table)
       do i=2,size(table%hm_mass)
          if(table%hm_z(i)/=table%hm_z(i-1))cycle
          count_edges=count_edges+1
          edges(count_edges)=.5d0*(table%hm_mass(i)+table%hm_mass(i-1))
          if(strict_cutoff.and.table%hm_mass(i-1)==lc18_set_r_cutoff_mass)then
             edges(count_edges)=lc18_set_r_cutoff_mass
          endif
       enddo
       if(allocated(table%agb_terminal_row))then
          ! Split every AGB nearest-node cell. This makes the WD inventory
          ! independent of quadrature-bin count even at a discrete event.
          do i=1,size(table%agb_terminal_row)
             row=table%agb_terminal_row(i);right=huge(1d0)
             do j=1,size(table%agb_terminal_row)
                other=table%agb_terminal_row(j)
                if(table%birth_metallicity(row)/=table%birth_metallicity(other))cycle
                if(table%initial_mass(other)>table%initial_mass(row))right=min(right,table%initial_mass(other))
             enddo
             if(right==huge(1d0))cycle
             count_edges=count_edges+1;edges(count_edges)=.5d0*(table%initial_mass(row)+right)
          enddo
       endif
       do i=2,count_edges
          swap=edges(i);j=i-1
          do while(j>=1)
             if(edges(j)<=swap)exit
             edges(j+1)=edges(j);j=j-1
          enddo
          edges(j+1)=swap
       enddo
    edges=edges(:count_edges)
    ierr=0
  end subroutine build_source_mass_edges

  subroutine mixed_source_weights(table,population,n_mass_bins,weights,ierr)
    ! Identical extensive photon and material weighting. No renormalization
    ! of the supported source subset and no independent AGB nearest grid.
    type(stellar_yield_table_t),intent(in)::table
    type(stellar_population_t),intent(in)::population
    integer,intent(in)::n_mass_bins
    real(stellar_dp),allocatable,intent(out)::weights(:)
    integer,intent(out)::ierr
    real(stellar_dp),allocatable::edges(:),zs(:)
    real(stellar_dp)::lo,hi,fraction,total
    integer::j,b,node,status
    ierr=1
    if(table%high_mass_version/=5.or..not.table%high_mass_ready)return
    if(population%imf_mass_min/=.08d0.or.population%imf_mass_max/=600d0)return
    call build_source_mass_edges(table,population,n_mass_bins,edges,status)
    if(status/=0)return
    allocate(weights(size(table%hm_mass)));weights=0
    zs=pack(table%hm_z,[.true.,table%hm_z(2:)/=table%hm_z(:size(table%hm_z)-1)])
    call calculate_imf_mass_fraction(population%imf_id,.08d0,600d0,2d0,600d0,total,status)
    if(status/=0)return
    do j=1,size(zs)
       do b=1,size(edges)-1
          lo=max(2d0,edges(b));hi=min(600d0,edges(b+1))
          if(hi<=lo)cycle
          node=high_mass_source_node(table,sqrt(lo*hi),zs(j))
          if(node==0)return
          call calculate_imf_mass_fraction(population%imf_id,.08d0,600d0,lo,hi,fraction,status)
          if(status/=0)return
          weights(node)=weights(node)+fraction/table%hm_mass(node)
       enddo
       if(abs(sum(weights*table%hm_mass,mask=table%hm_z==zs(j))-total)>1d-12)return
    enddo
    ierr=0
  end subroutine


  subroutine calculate_imf_normalization(imf_id, mass_min, mass_max, &
       normalization, ierr)
    integer, intent(in) :: imf_id
    real(stellar_dp), intent(in) :: mass_min, mass_max
    real(stellar_dp), intent(out) :: normalization
    integer, intent(out) :: ierr

    real(stellar_dp) :: integral

    ierr = 0
    normalization = 0.0_stellar_dp
    if (.not. ieee_is_finite(mass_min) .or. .not. ieee_is_finite(mass_max) .or. &
         mass_min < 0.08_stellar_dp .or. mass_max <= mass_min) then
       ierr = 1
       return
    end if
    select case (imf_id)
    case (imf_salpeter)
       integral = integrate_power_law(mass_min, mass_max, -1.35_stellar_dp, &
            1.0_stellar_dp)
    case (imf_kroupa)
       integral = 0.0_stellar_dp
       if (mass_min < 0.5_stellar_dp) integral = integral + &
            integrate_power_law(mass_min, min(mass_max,0.5_stellar_dp), &
            -0.3_stellar_dp, 2.0_stellar_dp)
       if (mass_max > 0.5_stellar_dp) integral = integral + &
            integrate_power_law(max(mass_min,0.5_stellar_dp), mass_max, &
            -1.3_stellar_dp, 1.0_stellar_dp)
    case (imf_chabrier)
       integral = 0.0_stellar_dp
       if (mass_min < 1.0_stellar_dp) integral = integral + &
            integrate_chabrier_low(mass_min, min(mass_max,1.0_stellar_dp))
       if (mass_max > 1.0_stellar_dp) integral = integral + &
            integrate_power_law(max(mass_min,1.0_stellar_dp), mass_max, &
            -1.3_stellar_dp, chabrier_high_amplitude)
    case (imf_miller_scalo)
       integral = integrate_miller_scalo_mass(mass_min, mass_max)
    case (imf_popiii)
       integral = 0.0_stellar_dp
       if (mass_max > 10.0_stellar_dp .and. mass_min < 100.0_stellar_dp) &
            integral = integral + integrate_power_law(max(mass_min,10.0_stellar_dp), &
            min(mass_max,100.0_stellar_dp), 1.5_stellar_dp, 0.1_stellar_dp)
       if (mass_max > 100.0_stellar_dp) integral = integral + &
            100.0_stellar_dp * (mass_max-max(mass_min,100.0_stellar_dp))
    case default
       ierr = 1
       return
    end select

    if (.not. ieee_is_finite(integral) .or. integral <= 0.0_stellar_dp) then
       ierr = 1
       return
    end if
    normalization = 1.0_stellar_dp / integral
  end subroutine calculate_imf_normalization

  subroutine calculate_imf_mass_fraction(imf_id, mass_min, mass_max, &
       interval_min, interval_max, fraction, ierr)
    ! Return the initial-mass fraction in one explicitly supplied interval.
    ! The interval must already be clipped to the configured IMF support;
    ! silently clipping it here would hide a fate-map/domain mismatch.
    integer, intent(in) :: imf_id
    real(stellar_dp), intent(in) :: mass_min, mass_max
    real(stellar_dp), intent(in) :: interval_min, interval_max
    real(stellar_dp), intent(out) :: fraction
    integer, intent(out) :: ierr

    real(stellar_dp) :: normalization, integral

    fraction = 0.0_stellar_dp
    ierr = 0
    if (.not. ieee_is_finite(mass_min) .or. .not. ieee_is_finite(mass_max) .or. &
         .not. ieee_is_finite(interval_min) .or. &
         .not. ieee_is_finite(interval_max) .or. mass_min < 0.08_stellar_dp .or. &
         mass_max <= mass_min .or. interval_max <= interval_min .or. &
         interval_min < mass_min .or. interval_max > mass_max) then
       ierr = 1
       return
    end if

    call calculate_imf_normalization(imf_id, mass_min, mass_max, normalization, ierr)
    if (ierr /= 0) return

    select case (imf_id)
    case (imf_salpeter)
       integral = integrate_power_law(interval_min, interval_max, &
            -1.35_stellar_dp, 1.0_stellar_dp)
    case (imf_kroupa)
       integral = 0.0_stellar_dp
       if (interval_min < 0.5_stellar_dp) integral = integral + &
            integrate_power_law(interval_min, min(interval_max,0.5_stellar_dp), &
            -0.3_stellar_dp, 2.0_stellar_dp)
       if (interval_max > 0.5_stellar_dp) integral = integral + &
            integrate_power_law(max(interval_min,0.5_stellar_dp), interval_max, &
            -1.3_stellar_dp, 1.0_stellar_dp)
    case (imf_chabrier)
       integral = 0.0_stellar_dp
       if (interval_min < 1.0_stellar_dp) integral = integral + &
            integrate_chabrier_low(interval_min, min(interval_max,1.0_stellar_dp))
       if (interval_max > 1.0_stellar_dp) integral = integral + &
            integrate_power_law(max(interval_min,1.0_stellar_dp), interval_max, &
            -1.3_stellar_dp, chabrier_high_amplitude)
    case (imf_miller_scalo)
       integral = integrate_miller_scalo_mass(interval_min, interval_max)
    case (imf_popiii)
       integral = 0.0_stellar_dp
       if (interval_max > 10.0_stellar_dp .and. interval_min < 100.0_stellar_dp) &
            integral = integral + integrate_power_law(max(interval_min,10.0_stellar_dp), &
            min(interval_max,100.0_stellar_dp), 1.5_stellar_dp, 0.1_stellar_dp)
       if (interval_max > 100.0_stellar_dp) integral = integral + &
            100.0_stellar_dp * (interval_max-max(interval_min,100.0_stellar_dp))
    case default
       ierr = 1
       return
    end select

    fraction = normalization * integral
    if (.not. ieee_is_finite(fraction) .or. fraction < 0.0_stellar_dp .or. &
         fraction > 1.0_stellar_dp + 1.0e-12_stellar_dp) then
       fraction = 0.0_stellar_dp
       ierr = 1
    end if
  end subroutine calculate_imf_mass_fraction

  pure real(stellar_dp) function integrate_power_law(mass_min, mass_max, &
       exponent, amplitude)
    real(stellar_dp), intent(in) :: mass_min, mass_max, exponent, amplitude

    integrate_power_law = 0.0_stellar_dp
    if (mass_max <= mass_min) return
    integrate_power_law = amplitude * &
         (mass_max**(exponent+1.0_stellar_dp) - &
          mass_min**(exponent+1.0_stellar_dp)) / &
         (exponent+1.0_stellar_dp)
  end function integrate_power_law

  pure real(stellar_dp) function integrate_miller_scalo_mass(mass_min, mass_max)
    ! Integral of m*phi(m) for the continuous Miller-Scalo three-power-law
    ! approximation (dN/dm slopes -1.4, -2.5, -3.3; breaks 1 and 10 Msun).
    ! End slopes continue over the explicitly configured IMF support.
    real(stellar_dp), intent(in) :: mass_min, mass_max

    integrate_miller_scalo_mass = 0.0_stellar_dp
    if (mass_min < 1.0_stellar_dp) integrate_miller_scalo_mass = &
         integrate_power_law(mass_min, min(mass_max,1.0_stellar_dp), &
         -0.4_stellar_dp, 1.0_stellar_dp)
    if (mass_max > 1.0_stellar_dp .and. mass_min < 10.0_stellar_dp) &
         integrate_miller_scalo_mass = integrate_miller_scalo_mass + &
         integrate_power_law(max(mass_min,1.0_stellar_dp), min(mass_max,10.0_stellar_dp), &
         -1.5_stellar_dp, 1.0_stellar_dp)
    if (mass_max > 10.0_stellar_dp) integrate_miller_scalo_mass = &
         integrate_miller_scalo_mass + &
         integrate_power_law(max(mass_min,10.0_stellar_dp), mass_max, &
         -2.3_stellar_dp, 10.0_stellar_dp**0.8_stellar_dp)
  end function integrate_miller_scalo_mass

  pure real(stellar_dp) function integrate_chabrier_low(mass_min, mass_max)
    real(stellar_dp), intent(in) :: mass_min, mass_max
    real(stellar_dp), parameter :: log_mean = log10(0.079_stellar_dp)
    real(stellar_dp), parameter :: sigma = 0.69_stellar_dp
    real(stellar_dp), parameter :: ln10 = log(10.0_stellar_dp)
    real(stellar_dp), parameter :: sqrt_two = sqrt(2.0_stellar_dp)
    real(stellar_dp), parameter :: sqrt_pi_over_two = &
         sqrt(acos(-1.0_stellar_dp)/2.0_stellar_dp)
    real(stellar_dp) :: shifted_mean, prefactor

    integrate_chabrier_low = 0.0_stellar_dp
    if (mass_max <= mass_min) return
    shifted_mean = log_mean + ln10*sigma**2
    prefactor = ln10 * exp(ln10*log_mean + &
         0.5_stellar_dp*(ln10*sigma)**2) * sigma * sqrt_pi_over_two
    integrate_chabrier_low = prefactor * &
         (erf((log10(mass_max)-shifted_mean)/(sqrt_two*sigma)) - &
          erf((log10(mass_min)-shifted_mean)/(sqrt_two*sigma)))
  end function integrate_chabrier_low

  real(stellar_dp) function evaluate_imf(mass, imf_id)
    real(stellar_dp), intent(in) :: mass
    integer, intent(in) :: imf_id

    evaluate_imf = 0.0_stellar_dp
    if (mass < 0.08_stellar_dp) return

    select case (imf_id)
    case (imf_salpeter)
       evaluate_imf = mass ** (-2.35_stellar_dp)
    case (imf_kroupa)
       if (mass < 0.5_stellar_dp) then
          evaluate_imf = (mass / 0.5_stellar_dp) ** (-1.3_stellar_dp) * &
               0.5_stellar_dp ** (-2.3_stellar_dp)
       else
          evaluate_imf = mass ** (-2.3_stellar_dp)
       end if
    case (imf_chabrier)
       if (mass < 1.0_stellar_dp) then
          evaluate_imf = (1.0_stellar_dp / mass) * &
               exp(-((log10(mass) - log10(0.079_stellar_dp)) ** 2) / &
               (2.0_stellar_dp * 0.69_stellar_dp ** 2))
       else
          evaluate_imf = chabrier_high_amplitude * mass ** (-2.3_stellar_dp)
       end if
    case (imf_miller_scalo)
       if (mass < 1.0_stellar_dp) then
          evaluate_imf = mass**(-1.4_stellar_dp)
       else if (mass < 10.0_stellar_dp) then
          evaluate_imf = mass**(-2.5_stellar_dp)
       else
          evaluate_imf = 10.0_stellar_dp**0.8_stellar_dp * mass**(-3.3_stellar_dp)
       end if
    case (imf_popiii)
       if (mass < 10.0_stellar_dp) then
          evaluate_imf = 0.0_stellar_dp
       else if (mass < 100.0_stellar_dp) then
          evaluate_imf = (mass / 100.0_stellar_dp) ** 0.5_stellar_dp
       else
          evaluate_imf = (mass / 100.0_stellar_dp) ** (-1.0_stellar_dp)
       end if
    end select
  end function evaluate_imf

  logical function cumulative_values_finite(state)
    type(stellar_cumulative_t), intent(in) :: state

    cumulative_values_finite = all(ieee_is_finite(state%dust_species)).and. &
         ieee_is_finite(state%returned_mass) .and. &
         ieee_is_finite(state%remnant_mass) .and. &
         ieee_is_finite(state%living_mass) .and. ieee_is_finite(state%energy) .and. &
         all(ieee_is_finite(state%momentum)) .and. &
         all(ieee_is_finite(state%ejected_mass)) .and. &
         all(ieee_is_finite(state%net_yield)) .and. &
         all(ieee_is_finite(state%channel_returned_mass)) .and. &
         all(ieee_is_finite(state%channel_energy)) .and. &
         all(ieee_is_finite(state%channel_momentum)) .and. &
         all(ieee_is_finite(state%channel_ejected_mass)) .and. &
         all(ieee_is_finite(state%channel_net_yield))
  end function cumulative_values_finite

end module stellar_ssp_sources
