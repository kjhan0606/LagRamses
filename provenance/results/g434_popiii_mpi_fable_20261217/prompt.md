# Plan review: primordial stellar sources for the RAR comparison

Q-GOAL first: assess alignment with an LCDM/QUMOND cosmological galaxy comparison that needs stellar and AGN feedback, metal enrichment, cooling/heating but excludes dust and ray tracing. Q-LEAN second: identify the smallest scientifically meaningful next step without proliferating gates. Then assess whether and under what evidence the existing RAR_POPIII source can safely run in MPI QUMOND and across restart. Do not presume it is valid; distinguish physics uncertainty from implementation bugs and stop conditions. You have only the excerpts below, no tools or repository access; identify assumptions.

Observed facts: a current composite FFT executable lacks RAR_POPIII. A z49 primordial small LCDM+gas fixture with this binary formed stars, then returned code 53 (source error 3), while its low nonzero-metallicity control ran. Older CPU binary with RAR_POPIII ran a four-step primordial LCDM fixture and a seven-step QUMOND primordial fixture on one rank. Current QUMOND and Newtonian Q-matched zoom runs are still running with the no-POPIII binary. No claim they have formed stars or failed. We are building an isolated binary with the existing compile-time PopIII module, no safety guard changes. The source check `nrestart==0` also excludes primordial stellar returns after a checkpoint restart; `ncpu==1` appears in the non-adaptive QUMOND branch, while the adaptive-birth branch currently does not impose it. We need to establish correct metal, mass, energy accounting and stable checkpoint behavior before production.

## Existing primordial LCDM run evidence

# Coexisting primordial and enriched star particles

Grammar 1752410 ran the same paired CDM and gas test as 1752395
with CPU build 1752310. Both decks changed only n_star from 0.01
to 0.001 H atoms per cubic centimetre. This sensitivity test used
one CPU, 8 GiB and a 15-minute limit. The actual decks were
/gpfs/kjhan/RAR_QUMOND/runs/g434_popiii_steps_1752410/allow/effective.nml
and /gpfs/kjhan/RAR_QUMOND/runs/g434_popiii_steps_1752410/block/effective.nml.
With nstepmax=4, noutput=1, aout=1.1, tout=1e100 and both periodic
intervals 1000000000, there were zero dumps and backups. Initial free
space was 192121587892224 bytes.

The third update produced 40 births including 25 with positive Z
inside the enriched history. The fourth update recorded 90 primordial
transactions and 25 nonprimordial transactions, matching the cumulative
birth counts by population. Another 23 enriched stars formed in this
last update. The blocked run formed none. Transaction counts include
zero-return intervals. Classification here checks population counts
and the primordial age histories, not a persistent ID match across MPI
ranks. The initial gas was explicitly metal free. No birth tested the
open interval between zero and the minimum positive grid point.

The paired baryon difference stayed below 1.2e-15 in code units.
The reported maximum relative error compares primordial transfers
against the integrated IMF. It is not a calibration error for enriched
yields or a measure of convergence. The artificial density criterion,
coarse mesh, restricted IMF and thermal coupling are unsuitable as
estimates of the cosmic fraction of first-generation stars.


## Source (only key functions)

```fortran
  subroutine deposit_one_star(ilevel, parent_grid, ipart, ierr)
#ifdef RAR_POPIII
    use poisson_commons, only: qh_stellar_pic,qh_stellar_sources,qh_evolve,qh_regrid,qh_sink_sources
#endif
    integer, intent(in) :: ilevel, parent_grid, ipart
    integer, intent(out) :: ierr
    logical :: apply_ia
    type(stellar_population_t) :: population
    type(stellar_source_t) :: source
    type(stellar_population_ledger_t) :: population_ledger
    real(stellar_dp) :: age_code, code_dt, previous_age_gyr, age_gyr, dt_gyr
    real(stellar_dp) :: scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2
    real(stellar_dp) :: scale_mass, scale_momentum, scale_energy,cr_energy,cr_snia_energy
#if defined(SNRT) && defined(DUST_LIVE)
    real(stellar_dp) :: dust_source,dust_specific_u,dust_source_u,dust_sn_energy,dust_fe_source,available_fe
    real(stellar_dp) :: pah_source,pah_source_u,pah_source_binding
#ifdef DUST_DYNAMICS
    real(stellar_dp)::injected_phase(ndust_phase),injected_momentum(3,ndust_phase)
    integer::phase_bin,phase_index
#endif
#endif
    real(stellar_dp) :: returned_code, snii_returned_code, snia_returned_code
    real(stellar_dp) :: volume
    real(stellar_dp) :: snia_expected_events, snia_available_msun
    real(stellar_dp) :: snia_prior_events, effective_remaining_code
    real(stellar_dp) :: ejecta_code(n_stellar_elements), metal_ejecta_code
    real(stellar_dp) :: untracked_ejecta_msun, metal_ejecta_msun
    real(stellar_dp) :: ledger_remaining_code, ledger_scale
    real(stellar_dp) :: generic_remaining_code, prior_snia_returned_code
    real(stellar_dp) :: particle_mass_before_code
    real(stellar_dp) :: particle_mass_scale
    real(stellar_dp) :: generic_delta(nvar), snia_delta(nvar)
    real(stellar_dp) :: staged_delta(nvar), current_row(nvar), proposed_row(nvar)
    real(stellar_dp) :: mp_after, next_indtab
    integer :: snia_element_var(n_stellar_elements)
    integer :: snia_ledger_ierr, snia_bridge_ierr
    integer :: snia_accounting_ierr
    integer :: source_ierr, target_cell, element, lock_index
    integer :: progress_ierr, units_ierr
    integer :: accounting_status
    character(len=8) :: accounting_switch
    logical :: located, should_deposit
    type(stellar_progress_t) :: progress
    type(snia_event_budget_t) :: snia_budget

    ierr = 0
    age_code = texp - tpp(ipart)
    call progress_initialize(progress, indtab(ipart), progress_ierr)
    if (progress_ierr /= progress_ok) then
       ierr = 40
       return
    end if
    call progress_begin(progress, age_code, source_tolerance, should_deposit, &
         code_dt, progress_ierr)
    if (progress_ierr /= progress_ok) then
       ierr = 41
       return
    end if
    if (.not. should_deposit) return

    call units(scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2)
    scale_mass = scale_d * scale_l**3 / solar_mass_cgs
    scale_momentum = scale_d * scale_l**3 * scale_v
    scale_energy = scale_d * scale_l**3 * scale_v**2
    if (scale_mass <= 0.0d0 .or. scale_momentum <= 0.0d0 .or. &
         scale_energy <= 0.0d0) then
       call progress_abort(progress, progress_ierr)
       ierr = 42
       return
    end if

    call code_time_to_age_gyr(age_code, scale_t, aexp, age_gyr, units_ierr)
    if (units_ierr /= units_ok) then
       call progress_abort(progress, progress_ierr)
       ierr = 43
       return
    end if
    call code_time_to_age_gyr(progress%committed_age_code, scale_t, aexp, &
         previous_age_gyr, units_ierr)
    if (units_ierr /= units_ok) then
       call progress_abort(progress, progress_ierr)
       ierr = 44
       return
    end if
    call code_interval_to_age_gyr(code_dt, scale_t, aexp, dt_gyr, units_ierr)
    if (units_ierr /= units_ok .or. dt_gyr <= 0.0d0 .or. &
         age_gyr <= previous_age_gyr) then
       call progress_abort(progress, progress_ierr)
       ierr = 45
       return
    end if

    population%formation_time = tpp(ipart)
    population%initial_mass = mp0(ipart) * scale_mass
    population%current_mass = mp(ipart) * scale_mass
    if (.not. ieee_is_finite(zp(ipart)) .or. zp(ipart) < 0.0d0) then
       call progress_abort(progress, progress_ierr)
       ierr = 49
       return
    end if
    population%birth_metallicity = zp(ipart)
    population%birth_mass_fraction = 0.0d0
    population%imf_id = default_imf_id
    population%imf_mass_min = configured_imf_mass_min
    population%imf_mass_max = configured_imf_mass_max
    population%population_id = population_model_id
    population%binary_fraction = configured_binary_fraction
    population%yield_basis_id = yield_source_basis_id
    population%pisn_enabled = enable_pisn
    if (population%initial_mass <= 0.0d0) then
       call progress_commit(progress, progress_ierr)
       if (progress_ierr /= progress_ok) then
          ierr = 46
          return
       end if
       call progress_export(progress, indtab(ipart), progress_ierr)
       if (progress_ierr /= progress_ok) ierr = 47
       return
    end if

    apply_ia=enable_snia
#ifdef RAR_POPIII
    if(population%birth_metallicity==0d0)then
       apply_ia=.false.
       source_ierr=5
       ! The composite cosmological PIC path admits only a fresh baryon mesh.
       if(enable_snii.and.all(active_element).and.nrestart==0.and..not.cr_enabled.and. &
            (rar_adaptive_birth.or.(qh_evolve.and.qh_stellar_pic.and.qh_stellar_sources.and. &
             (ic_refmap_fixed.neqv.qh_regrid).and.(sink.eqv.qh_sink_sources).and.ncpu==1))) &
            call p3_source(population%initial_mass,previous_age_gyr,age_gyr,source,population_ledger,source_ierr)
    else
#endif
    call compute_stellar_source_increment(yield_table, population, &
         previous_age_gyr, age_gyr, configured_channel_mass_min, &
         configured_channel_mass_max, &
         phase0_mass_bins, source, source_ierr, population_ledger)
#ifdef RAR_POPIII
    endif
#endif
    if (source_ierr /= 0) then
       ierr = 50 + source_ierr
       if (myid == 1) write(*,*) 'Phase 0 source evaluation failed: ', source_ierr
       call progress_abort(progress, progress_ierr)
       return
    end if

#ifdef STELLAR_RADIOACTIVE
    call age_radioactive_source(yield_table,population,previous_age_gyr,age_gyr, &
         configured_channel_mass_min,configured_channel_mass_max,phase0_mass_bins,source,source_ierr)
    if(source_ierr/=0)then
       ierr=160+source_ierr
       if(myid==1)write(*,*)'Radioactive interval source failed: ',source_ierr
       call progress_abort(progress,progress_ierr)
       return
    endif
#endif
    if (.not. ieee_is_finite(source%returned_mass) .or. &
         .not. ieee_is_finite(source%energy) .or. source%returned_mass < 0.0d0 .or. &
         source%energy < 0.0d0 .or. &
         .not. all(ieee_is_finite(source%momentum)) .or. &
         .not. all(ieee_is_finite(source%ejected_mass)) .or. &
         .not. all(ieee_is_finite(source%net_yield)) .or. &
         .not. all(ieee_is_finite(source%channel_returned_mass)) .or. &
         .not. all(ieee_is_finite(source%channel_energy)) .or. &
         .not. all(ieee_is_finite(source%channel_momentum)) .or. &
         .not. all(ieee_is_finite(source%channel_ejected_mass)) .or. &
         .not. all(ieee_is_finite(source%channel_net_yield))) then
       ierr = 84
       if (myid == 1) write(*,*) 'Phase 0 source increment is non-finite or negative'
       call progress_abort(progress, progress_ierr)
       return
    end if

    particle_mass_before_code = mp(ipart)
    returned_code = source%returned_mass / scale_mass
    particle_mass_scale = max(abs(mp0(ipart)), tiny(1.0d0))
    if (returned_code < -source_tolerance * particle_mass_scale .or. &
         returned_code > mp(ipart) + source_tolerance * particle_mass_scale) then
       ierr = 60
       if (myid == 1) write(*,*) 'Phase 0 returned mass violates star ledger'
       call progress_abort(progress, progress_ierr)
       return
    end if
    returned_code = max(0.0d0, min(returned_code, mp(ipart)))
    generic_remaining_code = (population_ledger%living_mass + &
         population_ledger%remnant_mass) / scale_mass
    ledger_scale = max(particle_mass_scale, abs(mp(ipart)), &
         abs(generic_remaining_code))
    if (.not. ieee_is_finite(generic_remaining_code) .or. &
         generic_remaining_code < -source_tolerance * particle_mass_scale) then
       ierr = 72
       if (myid == 1) write(*,*) &
            'Phase 0 cumulative population ledger is invalid'
       call progress_abort(progress, progress_ierr)
       return
    end if
    ! The approved FP2 baseline has zero terminal remnant per Ia and returns
    ! exactly the debited WD mass.  Under that explicit invariant, an
    ! already-applied Ia return is recoverable from the persisted RAMSES
    ! particle mass and the generic cumulative ledger; this keeps restart
    ! state deterministic without inventing a second in-memory cursor.
    call reconstruct_prior_snia_return(particle_mass_before_code, returned_code, &
         generic_remaining_code, particle_mass_scale, source_tolerance, &
         prior_snia_returned_code, snia_accounting_ierr)
    if (snia_accounting_ierr /= snia_accounting_ok) then
       ierr = 73
       if (myid == 1) write(*,*) &
            'Phase 0 persisted particle mass is inconsistent with its ledger'
       call progress_abort(progress, progress_ierr)
       return
    end if
    prior_snia_returned_code = max(0.0d0, prior_snia_returned_code)
    if (.not. apply_ia .and. prior_snia_returned_code > &
         source_tolerance * particle_mass_scale) then
       ierr = 74
       if (myid == 1) write(*,*) &
            'Phase 0 found prior SNIa return while SNIa is disabled'
       call progress_abort(progress, progress_ierr)
       return
    end if
    snii_returned_code = delayed_cooling_source_mass(source) / scale_mass
    if (snii_returned_code < -source_tolerance * particle_mass_scale .or. &
         snii_returned_code > returned_code + &
         source_tolerance * particle_mass_scale) then
       ierr = 62
       if (myid == 1) write(*,*) 'Phase 0 SNII return violates channel ledger'
       call progress_abort(progress, progress_ierr)
       return
    end if
    snii_returned_code = max(0.0d0, min(snii_returned_code, returned_code))
    ejecta_code = source%ejected_mass / scale_mass
    if (any(ejecta_code < -source_tolerance * particle_mass_scale)) then
       ierr = 61
       call progress_abort(progress, progress_ierr)
       return
    end if
    ejecta_code = max(0.0d0, ejecta_code)
    untracked_ejecta_msun = untracked_ejecta_mass(source%returned_mass, &
         source%ejected_mass)
    if (untracked_ejecta_msun < -source_tolerance * &
         max(population%initial_mass, abs(source%returned_mass), &
         tiny(1.0d0))) then
       ierr = 65
       if (myid == 1) write(*,*) 'Phase 0 tracked ejecta exceed returned mass'
       call progress_abort(progress, progress_ierr)
       return
    end if
    metal_ejecta_msun = generic_metal_ejecta_mass(source%returned_mass, &
    
```

## Primordial source implementation

```fortran
  ! Restricted primordial SSP only. Heger & Woosley 2010, VizieR J/ApJ/724/341
  ! S4 1.2 B no mixing, Schaerer 2002 Table 4 no-mass-loss lifetimes.
  ! Salpeter over 10-100 Msun. Terminal release, no separate wind or Ia.
  real(stellar_dp) function p3_turnoff(t_myr) result(m)
    real(stellar_dp),intent(in)::t_myr
    real(stellar_dp)::w
    integer::i
    m=100d0
    if(t_myr<=p3_life_myr(size(p3_life_myr)))return
    do i=2,size(p3_life_myr)
       if(t_myr>=p3_life_myr(i))then
          w=log(t_myr/p3_life_myr(i))/log(p3_life_myr(i-1)/p3_life_myr(i))
          m=max(10d0,min(100d0,p3_life_mass(i)*(p3_life_mass(i-1)/p3_life_mass(i))**w))
          return
       endif
    enddo
  end function

  subroutine p3_integral(lo,hi,gas,events,dead)
    real(stellar_dp),intent(in)::lo,hi
    real(stellar_dp),intent(out)::gas(12),events,dead
    real(stellar_dp),parameter::norm=(10d0**(-0.35d0)-100d0**(-0.35d0))/0.35d0
    real(stellar_dp)::a,b,x,y,n,dm,w,h
    integer::i
    gas=0d0
    events=0d0
    dead=0d0
    do i=1,size(p3_mass)-1
       x=p3_mass(i)
       y=p3_mass(i+1)
       a=max(x,lo)
       b=min(y,hi)
       if(b<=a)cycle
       ! Integrate 1 and M against M^-2.35. Use a midpoint for narrow
       ! slices to avoid cancellation when the two limits nearly coincide.
       h=(b-a)/a
       if(h<1d-7)then
          n=(b-a)*((a+b)*0.5d0)**(-2.35d0)/norm
          dm=n*(a+b)*0.5d0
       else
          n=(a**(-1.35d0)-b**(-1.35d0))/(1.35d0*norm)
          dm=(a**(-0.35d0)-b**(-0.35d0))/(0.35d0*norm)
       endif
       w=(dm-x*n)/(y-x)
       gas=gas+(n-w)*p3_grid(i,:)+w*p3_grid(i+1,:)
       events=events+n
       dead=dead+dm
    enddo
  end subroutine

  subroutine p3_source(birth,t0,t1,src,budget,status_p3)
    use stellar_enrichment_contract,only:clear_source
    use stellar_population_ledger,only:clear_population_ledger
    real(stellar_dp),intent(in)::birth,t0,t1
    type(stellar_source_t),intent(out)::src
    type(stellar_population_ledger_t),intent(out)::budget
    integer,intent(out)::status_p3
    real(stellar_dp)::gas(12),cum(12),lo,hi,n,nd,dead,dm
    status_p3=5
    call clear_source(src)
    call clear_population_ledger(budget)
    if(.not.all(ieee_is_finite([birth,t0,t1])).or.birth<=0.or.t0<0.or.t1<=t0)return
    lo=p3_turnoff(t1*1000d0)
    hi=p3_turnoff(t0*1000d0)
    call p3_integral(lo,hi,gas,n,dm)
    call p3_integral(lo,100d0,cum,nd,dead)
    if(any(gas<0).or.any(cum<0).or.sum(gas)>dm.or.sum(cum)>dead.or.dead>1d0+1d-12)return
    src%returned_mass=birth*sum(gas)
    src%ejected_mass=birth*gas(1:11)
    src%energy=birth*n*1.2d51
    src%channel_energy(channel_snii)=src%energy
    src%channel_returned_mass(channel_snii)=src%returned_mass
    src%channel_ejected_mass(channel_snii,:)=src%ejected_mass
    budget%initial_mass=birth
    budget%returned_mass=birth*sum(cum)
    budget%living_mass=birth*max(0d0,1d0-dead)
    ! Implied retained mass, not a tabulated remnant mass.
    budget%remnant_mass=birth*(dead-sum(cum))
    budget%tracked_ejecta_mass=birth*sum(cum(1:11))
    budget%untracked_ejecta_mass=birth*cum(12)
    budget%channel_returned_mass(channel_snii)=budget%returned_mass
    budget%channel_remnant_mass(channel_snii)=budget%remnant_mass
    budget%channel_tracked_ejecta_mass(channel_snii)=budget%tracked_ejecta_mass
    budget%channel_untracked_ejecta_mass(channel_snii)=budget%untracked_ejecta_mass
    status_p3=0
  end subroutine

```
