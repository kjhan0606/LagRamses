# Plan review: below-grid stellar metallicity in RAR hydro

Q-GOAL first: assess alignment with the LCDM versus QUMOND galaxy project (cooling/heating, stellar and AGN feedback, enrichment, no dust or RT). Q-LEAN second: recommend the smallest path that addresses a genuine blocker without multiplying checks. Then evaluate scientifically and technically whether one of these explicit candidate models can safely cover 0 < birth Z < the enriched table minimum Zmin=1e-11: (A) evaluate the enriched source at Zmin as a labelled nearest-grid extrapolation while retaining the true stellar metallicity and mass everywhere else, (B) use the primordial source on the sub-grid interval, or (C) leave fail-closed. Address the discontinuity at Z=0, whether a linear mixture would have coherent IMF and SNIa/ledger bookkeeping, the absence of physical calibration, mass/element accounting, per-particle time history and restart consistency. Specify the smallest quantitative tests and stop conditions. Do not infer permission to silently change cosmological initial conditions or an observationally calibrated transition. You have only these excerpts; make assumptions explicit.

Measured: source has exact-zero RAR_POPIII branch and high-mass interpolator minimum 1e-11. Grammar 1766928 ran identical one-rank four-step small loaded-BH CDM+gas fixtures, initial Z=0, 2^-40, 2^-26; first two physically primordial/ultralow cases have H=.75, He rounded to .25, carbon=Z. All use a binary with RAR_POPIII. The Z=0 and 2^-26 cases completed; first stars born at 2^-40 retain 9.094947e-13 metallicity and yield computation stops with source code 3 / MPI abort 53. Current major cosmological jobs have not formed stars in their last recorded inventories; their present binaries do not compile RAR_POPIII. Model A would be opt-in and diagnostic, not a silent rewrite of zp, initial chemistry, or main runs. Candidate initial composition floors are not adopted.

## Measured summary

{
  "cases": {
    "zero": {
      "srun_status": 0,
      "outcome": "completed",
      "birth_composition_records": 149,
      "popiii_transactions": 203,
      "source_errors": []
    },
    "subgrid": {
      "srun_status": 53,
      "outcome": "stellar_source_domain_rejection",
      "birth_composition_records": 38,
      "popiii_transactions": 0,
      "source_errors": [
        "3"
      ]
    },
    "low": {
      "srun_status": 0,
      "outcome": "completed",
      "birth_composition_records": 149,
      "popiii_transactions": 0,
      "source_errors": []
    }
  },
  "scope": "Synthetic metallicity-domain probe; no production or cosmological inference."
}


## Previous review

# Plan review: RAR_POPIII in MPI QUMOND and across restart

Verdict: the plan is not ready for production. The unmodified RAR_POPIII binary can answer the MPI question, but it cannot survive a restart by construction. This review rests only on the excerpts; assumptions are listed at the end.

## Q-GOAL
The alignment is partial. The comparison needs some route from Z=0 gas to the enriched yield table, because the no-POPIII binary fails with code 53 on a primordial star. RAR_POPIII is one such route, but it is an enabling piece, not a science target, and it carries two risks for the differential comparison:

- **Energy normalisation:** Salpeter mass-normalised over 10–100 Msun gives about 0.045 events per Msun, so about 5×10⁴⁹ erg per Msun formed. That is several times a standard enriched population. Every star up to 100 Msun gets 1.2×10⁵¹ erg, including masses where the yields imply heavy fallback.
- **Model dependence:** first-star sites and timing differ between LCDM and baryon-only QUMOND, exactly where the MOND cosmology is least specified. An LCDM/QUMOND difference could then be set by PopIII feedback strength rather than gravity.

A uniform initial metallicity floor at or above the table minimum, identical in both models, is the more controlled baseline. Your low-Z control already ran with the current binary. I would make the floor the production baseline and keep PopIII as a sensitivity variant.

## Q-LEAN
One job with the new binary covers the MPI question. No new gate programme is needed.

- **Setup:** the existing small primordial fixture, QUMOND, adaptive-birth branch, about 4 ranks, run past the 10 Msun lifetime (about 20 Myr of stellar age).
- **Checkpoint:** write one mid-window, while primordial stars have partly committed progress.
- **Restart leg:** restart from that checkpoint with the same binary. The expected result is exit 55, which confirms it fails closed rather than silently dropping returns.

Do not compare 1-rank and N-rank runs bitwise, because stochastic births will differ. Judge by closed-box budgets instead.

## Can the existing source run in MPI QUMOND?
- **Non-adaptive branch:** no. `ncpu==1` fails, so the first primordial return gives code 55. This is by design, not a bug.
- **Adaptive-birth branch:** it will be admitted, but nothing in the evidence supports it yet. `rar_adaptive_birth` bypasses the `ncpu` test and also every `qh_*` and sink consistency test. Confirm that bypass is intended.

`p3_source` itself is a pure function of birth mass and the two ages, so it is rank-independent. The MPI risk lies in the particle state and the deposit:

- **Particle state:** `mp0`, `zp`, `tpp` and `indtab` must travel with the particle through rank migration and load balancing. Single-rank runs cannot expose a failure here.
- **Deposit:** it must land in an owned cell, with boundary updates afterwards.

Evidence that would be sufficient:

- At least one primordial star demonstrably migrates between ranks mid-window.
- Gas plus star mass is conserved to roundoff.
- For each tracked element and the untracked bin, the gas gain equals the summed transactions.
- Injected energy equals events × 1.2×10⁵¹ erg.
- Each primordial particle ends at `mp0 × (1 − cumulative return)`, with no codes 40, 60, 72, 73 or 74.

The existing 4-step and 7-step runs probably do not cover the full return window. Check that they contain nonzero returns at all.

## Restart
With `nrestart==0` in place, any Z=0 star present after a restart yields code 55 indefinitely, even after its returns are finished. Production with checkpoints is therefore impossible with the unmodified binary.

The ledger design looks restart-compatible in principle. It combines a cumulative budget with the persisted `mp` and `indtab`, and exact zero survives I/O. The open question is what the guard protects. Its comment refers to the PIC baryon mesh, not the source.

Relaxing the guard is your decision. Take it only after:

- identifying which mesh state is not checkpointed;
- confirming the adaptive branch does not use that state;
- showing that a continuous run and a restarted run give identical per-particle cumulative returns for stars born before the checkpoint.

## Physics uncertainty versus bugs
- **Physics, declare and do not gate:** the IMF range, uniform explosion energy, no pair-instability supernovae, the implied remnant mass, thermal coupling, and the artificial density threshold.
- **Untested implementation gap, the most important one:** births with 0 < Z < Zmin. This is the generic state right after the first enrichment, and no run has exercised it. It may return code 53 even with PopIII enabled.
- **Negative Z:** if advection produces a negative Z, the result is code 49.

## Stop conditions
- Any code 55, 53 or 49 in a production configuration.
- Code 73 or 74 after migration or restart.
- An element budget mismatch above roundoff.
- A primordial particle that still has living mass after the window.

The running no-POPIII zooms will exit 53 at the first primordial return if their gas is strictly metal-free. That is the known limitation, not a new failure.

## Assumptions
- A nonzero `ierr` aborts the run.
- The deposit goes to a single owned cell.
- Births are stochastic and rank-dependent.
- The lifetime table spans roughly 3–20 Myr.


## Runtime source (key region)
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
         source%ejected_mass)
    metal_ejecta_code = metal_ejecta_msun / scale_mass
    if (.not. ieee_is_finite(metal_ejecta_code) .or. &
         metal_ejecta_code < -source_tolerance * particle_mass_scale) then
       ierr = 66
       call progress_abort(progress, progress_ierr)
       return
    end if
    metal_ejecta_code = max(0.0d0, metal_ejecta_code)

    snia_returned_code = 0.0d0
    snia_budget%wd_reservoir_debit = 0.0d0
    snia_budget%returned_mass = 0.0d0
    snia_budget%terminal_remnant_mass = 0.0d0
    snia_budget%energy = 0.0d0
    snia_budget%momentum = 0.0d0
    snia_budget%ejected_mass = 0.0d0
    snia_budget%net_yield = 0.0d0
    if (apply_ia) then
       if (.not. snia_runtime_contract_initialized) then
          ierr = 75
          call progress_abort(progress, progress_ierr)
          return
       end if
       if (abs(snia_physical%terminal_remnant_per_event) > &
            source_tolerance * max(1.0d0, snia_physical%wd_debit_per_event) .or. &
            abs(snia_physical%returned_mass_per_event - &
            snia_physical%wd_debit_per_event) > source_tolerance * &
            max(1.0d0, snia_physical%wd_debit_per_event)) then
          ! The persisted-mass restart reconstruction above is admitted only
          ! for this approved FP2 physical baseline.  A nonzero terminal
          ! remnant requires a versioned per-particle debit payload.
          ierr = 76
          if (myid == 1) write(*,*) &
               'Phase 0 SNIa baseline is incompatible with restart accounting'
          call progress_abort(progress, progress_ierr)
          return
       end if
       if (snia_population%mass_accounting == snia_accounting_strict_wd) then
          call check_agb_wd_causality(yield_table,population,snia_population,snia_physical%wd_debit_per_event, &
               previous_age_gyr,age_gyr,configured_channel_mass_min(channel_agb), &
               configured_channel_mass_max(channel_agb),phase0_mass_bins,snia_ledger_ierr)
          if(snia_ledger_ierr/=0)then
             ierr=82
             if(myid==1)write(*,*) 'AGB/SNIa rejected: WD supply cannot fund the DTD causally'
             call progress_abort(progress,progress_ierr)
             return
          endif
          snia_available_msun = population_ledger%channel_remnant_mass(channel_agb) - &
               prior_snia_returned_code * scale_mass
       else
          ! All generic channels for this interval have already been charged.
          ! This is total SSP mass available, NOT a manufactured WD reservoir.
          snia_available_msun = (particle_mass_before_code-returned_code)*scale_mass
       endif
       if (.not. ieee_is_finite(snia_available_msun) .or. &
            snia_available_msun < -source_tolerance * max(1.0d0, &
            population%initial_mass)) then
          ierr = 77
          call progress_abort(progress, progress_ierr)
          return
       end if
       snia_available_msun = max(0.0d0, snia_available_msun)
       call evaluate_snia_interval_events(snia_population, population%initial_mass, &
            previous_age_gyr, age_gyr, 1.0d0, snia_expected_events, snia_ledger_ierr, &
            birth_metallicity=population%birth_metallicity)
       if (snia_ledger_ierr /= snia_population_contract_ok) then
          ierr = 78
          call progress_abort(progress, progress_ierr)
          return
       end if
       ! The event builder enforces the unchanged N100 zero-remnant mass debit.
       ! In effective mode its mass-limit argument is total SSP capacity; no
       ! WD ledger setter or WD/remnant population mutation is used below.
       call build_snia_event_budget(snia_physical, snia_expected_events, &
            snia_available_msun, snia_budget, snia_ledger_ierr)
       if (snia_ledger_ierr /= snia_contract_ok) then
          ierr = 79
          call progress_abort(progress, progress_ierr)
          return
       end if
       if (snia_population%mass_accounting == snia_accounting_strict_wd) then
          call set_white_dwarf_reservoir(population_ledger, snia_available_msun, &
               source_tolerance, snia_ledger_ierr)
          if (snia_ledger_ierr /= population_ledger_ok) then
             ierr = 80
             call progress_abort(progress, progress_ierr)
             return
          end if
          call apply_snia_event_budget(population_ledger, snia_budget, &
               source_tolerance, snia_ledger_ierr)
          if (snia_ledger_ierr /= population_ledger_ok) then
             ierr = 81
             call progress_abort(progress, progress_ierr)
             return
          end if
       else
          call evaluate_snia_interval_events(snia_population, population%initial_mass, &
               0d0, previous_age_gyr, 1d0, snia_prior_events, snia_ledger_ierr, &
               birth_metallicity=population%birth_metallicity)
          if (snia_ledger_ierr /= snia_population_contract_ok) then
             ierr = 78
             call progress_abort(progress, progress_ierr)
             return
          endif
          call close_effective_snia_return(particle_mass_before_code,returned_code,generic_remaining_code, &
               prior_snia_returned_code,snia_prior_events*snia_physical%returned_mass_per_event/scale_mass, &
               snia_budget%returned_mass/scale_mass,particle_mass_scale,source_tolerance, &
               effective_remaining_code,snia_accounting_ierr)
          if (snia_accounting_ierr /= snia_accounting_ok) then
             ierr = 83
             if(myid==1)write(*,*) 'Effective SSP SNIa rejected: combined mass/DTD history does not close'
             call progress_abort(progress, progress_ierr)
             return
          endif
       endif
       snia_returned_code = snia_budget%returned_mass / scale_mass
    end if

    ledger_remaining_code = (population_ledger%living_mass + &
         population_ledger%remnant_mass) / scale_mass
    if (apply_ia) then
       if (snia_population%mass_accounting == snia_accounting_effective_ssp) &
            ledger_remaining_code = effective_remaining_code+prior_snia_returned_code
    endif
    ledger_scale = max(particle_mass_scale, abs(particle_mass_before_code), &
         abs(ledger_remaining_code))
    if (.not. ieee_is_finite(ledger_remaining_code) .or. &
         ledger_remaining_code < -source_tolerance * particle_mass_scale .or. &
         abs(particle_mass_before_code - returned_code - snia_returned_code - &
         (ledger_remaining_code - prior_snia_returned_code)) > &
         source_tolerance * ledger_scale) then
       ierr = 83
       if (myid == 1) write(*,*) &
            'Phase 0 combined stellar ledger does not close'
       call progress_abort(progress, progress_ierr)
       return
    end if

    call locate_star_cell(ilevel, parent_grid, ipart, target_cell, volume, located)
    if (.not. located .or. target_cell < 1 .or. target_cell > size(unew,1) .or. &
         .not. ieee_is_finite(volume) .or. volume <= 0.0d0) then
       ierr = 85
       call pr
```

## SSP source excerpt
```fortran
  subroutine integrate_ssp_channel(table, population, channel_id, age_gyr, &
       mass_min, mass_max, n_mass_bins, state, ierr)
    type(stellar_yield_table_t), intent(in) :: table
    type(stellar_population_t), intent(in) :: population
    integer, intent(in) :: channel_id, n_mass_bins
    real(stellar_dp), intent(in) :: age_gyr, mass_min, mass_max
    type(stellar_cumulative_t), intent(out) :: state
    integer, intent(out) :: ierr

    real(stellar_dp) :: imf_norm, log_min, log_max, dlog_mass
    real(stellar_dp) :: log_mass, mass, dm, n_stars
    real(stellar_dp) :: star_weight
    real(stellar_dp), allocatable :: edges(:),node_weights(:)
    real(stellar_dp)::zl,zh,wz,zw
    real(stellar_dp) :: left, right, fraction
    type(stellar_cumulative_t) :: star_state
    integer :: bin, provider_ierr, count_bins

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
       enddo
       state%channel_returned_mass(channel_id)=state%returned_mass
       state%channel_energy(channel_id)=state%energy
       state%channel_momentum(channel_id,:)=state%momentum
       state%channel_ejected_mass(channel_id,:)=state%ejected_mass
       state%channel_net_yield(channel_id,:)=state%net_yield
       if(.not.cumulative_values_finite(state))ierr=ssp_source_err_nonfinite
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
    ierr=1
    if(.not.table%high_
```

## Population and source contracts
```fortran
! Phase 0 contract for Fortran-native stellar mass return and enrichment.
!
! This module is deliberately independent of RAMSES internals.  It defines
! the common element ordering and the conserved quantities exchanged between
! the yield engine and the AMR deposition layer.

module stellar_enrichment_contract
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use stellar_enrichment_config, only: stellar_dp, n_stellar_elements, &
       n_stellar_channels, elem_h, elem_he, elem_c, elem_n, elem_o, elem_ne, &
       elem_mg, elem_si, elem_s, elem_ca, elem_fe, channel_wind, channel_agb, &
       channel_snii, channel_snia, channel_pisn
  implicit none

  ! Metadata required to evaluate a single-age stellar population.
  type :: stellar_population_t
     real(stellar_dp) :: formation_time = 0.0_stellar_dp
     real(stellar_dp) :: initial_mass = 0.0_stellar_dp
     real(stellar_dp) :: current_mass = 0.0_stellar_dp
     real(stellar_dp) :: birth_metallicity = 0.0_stellar_dp
     real(stellar_dp) :: birth_mass_fraction(n_stellar_elements) = 0.0_stellar_dp
     integer :: imf_id = -1
     real(stellar_dp) :: imf_mass_min = 0.0_stellar_dp
     real(stellar_dp) :: imf_mass_max = 0.0_stellar_dp
     integer :: population_id = -1
     real(stellar_dp) :: binary_fraction = 0.0_stellar_dp
     integer :: yield_basis_id = -1
     logical :: pisn_enabled = .false.
  end type stellar_population_t

  ! Cumulative state at one stellar population age.
  !
  ! ejected_mass is actual material returned to the gas.  net_yield is the
  ! newly produced/consumed component and may be negative.  The latter is not
  ! a gas-mass source term.
  type :: stellar_cumulative_t
     real(stellar_dp) :: dust_species(2)=0d0 ! C, MgFeSiO4; subset of gross ejecta
     real(stellar_dp) :: ejected_mass(n_stellar_elements)
     real(stellar_dp) :: net_yield(n_stellar_elements)
     real(stellar_dp) :: returned_mass
     real(stellar_dp) :: remnant_mass
     real(stellar_dp) :: living_mass
     real(stellar_dp) :: energy
     real(stellar_dp) :: momentum(3)
     real(stellar_dp) :: channel_returned_mass(n_stellar_channels)
     real(stellar_dp) :: channel_energy(n_stellar_channels)
     real(stellar_dp) :: channel_momentum(n_stellar_channels,3)
     real(stellar_dp) :: channel_ejected_mass(n_stellar_channels, &
                                               n_stellar_elements)
     real(stellar_dp) :: channel_net_yield(n_stellar_channels, &
                                            n_stellar_elements)
  end type stellar_cumulative_t

  ! Increment to be deposited during one hydrodynamic timestep.
  type :: stellar_source_t
     ! End-of-interval surviving Al26, Fe60. Subsets of actual gross ejecta;
     ! populated AFTER the ordinary channel sum, never an extra mass source.
     real(stellar_dp) :: radioactive_parent(2)=0d0
     real(stellar_dp) :: dust_species(2)=0d0
     ! Ephemeral donor ledger, not a new persisted population variable.
     ! C, olivine, metallic Fe, PAH constituent mass supplied by each channel.
     ! PAH H and C may come from different channels in the existing mixed-
     ! ejecta condensation model; column 4 counts their donated mass.
     real(stellar_dp) :: channel_condensed_mass(n_stellar_channels,4)=0d0
     real(stellar_dp) :: ejected_mass(n_stellar_elements)
     real(stellar_dp) :: net_yield(n_stellar_elements)
     real(stellar_dp) :: returned_mass
     real(stellar_dp) :: energy
     real(stellar_dp) :: momentum(3)
     real(stellar_dp) :: channel_returned_mass(n_stellar_channels)
     real(stellar_dp) :: channel_energy(n_stellar_channels)
     real(stellar_dp) :: channel_momentum(n_stellar_channels,3)
     real(stellar_dp) :: channel_ejected_mass(n_stellar_channels, &
                                               n_stellar_elements)
     real(stellar_dp) :: channel_net_yield(n_stellar_channels, &
                                            n_stellar_elements)
  end type stellar_source_t

contains

  logical function radioactive_source_valid(source) result(valid)
    type(stellar_source_t),intent(in)::source
    real(stellar_dp)::tol
    valid=.false.
    if(.not.all(ieee_is_finite(source%radioactive_parent)))return
    if(any(source%radioactive_parent<0))return
    if(all(source%radioactive_parent==0))then
       valid=.true.;return
    endif
    if(.not.ieee_is_finite(source%returned_mass))return
    if(.not.all(ieee_is_finite(source%ejected_mass)))return
    tol=64*epsilon(1d0)*abs(source%returned_mass)
    if(source%radioactive_parent(1)>source%returned_mass-sum(source%ejected_mass)+tol)return
    if(source%radioactive_parent(2)>source%ejected_mass(elem_fe)+tol)return
    valid=.true.
  end function radioactive_source_valid

  pure real(stellar_dp) function untracked_ejecta_mass(returned_mass, &
       ejected_mass)
    real(stellar_dp), intent(in) :: returned_mass
    real(stellar_dp), intent(in) :: ejected_mass(n_stellar_elements)

    ! The canonical table deliberately tracks only eleven elements.  Material
    ! from all other elements remains part of returned_mass and is recovered
    ! deterministically as this residual.  It is a total-metal source, not a
    ! fabricated contribution to any individually tracked element.
    untracked_ejecta_mass = returned_mass - sum(ejected_mass)
  end function untracked_ejecta_mass

  pure real(stellar_dp) function generic_metal_ejecta_mass(returned_mass, &
       ejected_mass)
    real(stellar_dp), intent(in) :: returned_mass
    real(stellar_dp), intent(in) :: ejected_mass(n_stellar_elements)

    generic_metal_ejecta_mass = &
         untracked_ejecta_mass(returned_mass, ejected_mass) + &
         sum(ejected_mass(elem_c:n_stellar_elements))
  end function generic_metal_ejecta_mass

  subroutine clear_cumulative(state)
    type(stellar_cumulative_t), intent(out) :: state

    state%ejected_mass = 0.0_stellar_dp
    state%dust_species = 0d0
    state%net_yield = 0.0_stellar_dp
    state%returned_mass = 0.0_stellar_dp
    state%remnant_mass = 0.0_stellar_dp
    state%living_mass = 0.0_stellar_dp
    state%energy = 0.0_stellar_dp
    state%momentum = 0.0_stellar_dp
    state%channel_returned_mass = 0.0_stellar_dp
    state%channel_energy = 0.0_stellar_dp
    state%channel_momentum = 0.0_stellar_dp
    state%channel_ejected_mass = 0.0_stellar_dp
    state%channel_net_yield = 0.0_stellar_dp
  end subroutine clear_cumulative

  subroutine clear_source(source)
    type(stellar_source_t), intent(out) :: source

    source%radioactive_parent=0d0
    source%ejected_mass = 0.0_stellar_dp
    source%dust_species = 0d0
    source%channel_condensed_mass=0d0
    source%net_yield = 0.0_stellar_dp
    source%returned_mass = 0.0_stellar_dp
    source%energy = 0.0_stellar_dp
    source%momentum = 0.0_stellar_dp
    source%channel_returned_mass = 0.0_stellar_dp
    source%channel_energy = 0.0_stellar_dp
    source%channel_momentum = 0.0_stellar_dp
    source%channel_ejected_mass = 0.0_stellar_dp
    source%channel_net_yield = 0.0_stell
```
