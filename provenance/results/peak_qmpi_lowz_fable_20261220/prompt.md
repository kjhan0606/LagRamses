Q-GOAL first. Assess alignment with a simulation-ready effective galaxy model with consistent mass, energy and element accounting. RAR aims at matched ΛCDM and baryon-only QUMOND zooms with stellar and AGN feedback, enrichment, cooling and heating, no live dust or RT. Q-LEAN second. Recommend the leanest meaningful test. Please answer in order, then list technical concerns. No tools. Max 350 words. Request a verdict on a bounded opt-in diagnostic only.

Evidence: four-rank MPI synchronized HDF5 restart successfully followed active pristine returns. A second density placement around MPI boundaries stopped on step 194 with source code 3, MPI abort 53, after a new star formed with a tiny positive birth metallicity. See diagnostic below. We do not claim direct cross-rank transfer. The code normally migrates stars to their owners before local feedback. We propose to combine the existing reviewed RAR_STELLAR_LOWZ_TABLE_FLOOR=1 sensitivity option with the separate experimental RAR_POPIII_Q_MPI build. Allow floor restarts only on the eligible synchronized schema-2 QUMOND MPI setup, verified source identity including floor value, nonlegacy cloud and checkpoint records, same counts/layout. Keep strict off by default, exact Z=0 on original primordial model, unmodified gas and persisted birth composition, detect discontinuity. Fresh and restarted comparison should include an already active low-Z star at midpoint, per-ID progress, source receipt, true saved metallicity, gas mass, thermal energy and elements. Reject switched policy both ways. No production adoption. Assess blockers, especially weak positive metal fraction, and global versus local evidence.
# Fable review of sub-grid stellar metallicity

The user authorized source excerpts and Grammar diagnostics to be sent to external Claude. A read-only `claude-fable-5-2` request returned the attached full response. It reviewed the measured source-code-53 failure at birth metallicity 2^-40 and compared three explicitly labelled choices: fail closed, evaluate the enriched source at the minimum table node, and route the interval through the primordial source. Fable recommends an opt-in source-lookup floor for a controlled diagnostic, preserving true particle and gas abundances, while retaining fail-closed behavior by default. It cautions that this is an uncalibrated extrapolation and creates a discontinuity at Z=0; a Pop III transition or a floor in the gas initial condition is a separate physical model choice. No main-run model or source guard has been changed by this review.

The reviewer requested checking the actual minimum table node, mass and element receipts, unchanged particle metallicities, per-particle histories, and checkpoint/restart consistency. Its numerical estimate of the physical effect of changing yield tables is not an empirically established error bound. The present Pop III restart guard and QUMOND MPI restriction remain independent issues.
# An uninterrupted age history for all 83 checkpoint stars

Grammar 1791736 compared [1791735](../peak_qmpi_1791735/) with its
continuation from step 192. The comparison joined the local slot
and transaction records to each immutable ID. It required exactly
one interval per existing star per completed step, exact binary64
age continuity including indtab at both ends and a matching step
counter. The star-formation sampler in star_formation.kjhan.f90
uses the cell coordinates, level and step for the random draw.
Two new IDs appeared after restart in both paths with matching
birth steps and masses.

| Measurement | Before checkpoint | Continuous suffix | Restarted suffix |
|---|---:|---:|---:|
| Stellar updates | 7,568 | 676 | 676 |
| Positive returns | 18 | 62 | 62 |
| Distinct returning IDs | 6 | 8 | 8 |
| Returned mass in solar masses | 2,609,106.62 | 11,505,623.92 | 11,505,623.92 |
| Source energy in erg | 4.74975e55 | 2.11734e56 | 2.11734e56 |

IDs 1–6 continued to return mass. IDs 7 and 8 first did so after
the checkpoint. No mass or energy discrepancy was measurable at
the precision of the per-star source logs. The test verified all
11 element receipts per event. It compared the summed deposited
gas variables to the global inventory change after reverse exchange,
before sink updates and cooling. The largest drift in gas plus stellar
mass was 2.22e-15 in box units. The largest normalized difference in
acceleration was 8.13e-15, with identical stellar masses, IDs and
stored progress at step 200.

Every positive transaction occurred on rank 3 (one-based). Each
receiver was owned by the depositing rank. This establishes continuity
in this four-rank test with localized star formation. It leaves
simultaneous returns on multiple ranks and off-rank receipt untested.
The gas stayed pristine at birth for all 85 stellar particles.
No black hole formed.
RAR_BIRTH_COMPOSITION_V1 193 7 1739 94   1.5596794255704828E-019   1.5596794255704828E-019   7.5999999046326050E-001   2.3999999463558247E-001   1.1932075287324801E-020   1.6657917230680167E-021   1.2890398465188953E-019   1.1548864227974157E-020   1.8678710201762948E-021   3.8985327718235309E-023   1.9532086052126676E-025   1.7165543172951144E-028   1.0699075360202744E-031
 High-mass previous cumulative failed:            1           3
Abort(53) on node 3 (rank 3 in comm 0): application called MPI_Abort(MPI_COMM_WORLD, 53) - process 3
    endif
#endif
    ! Explicit sensitivity-only extrapolation. Preserve the actual gas and
    ! star metallicities; use the minimum enriched node only for source lookup.
    ! Until a checkpoint contract is validated, refuse this mode on restart.
    lowz_env=''
    call get_environment_variable('RAR_STELLAR_LOWZ_TABLE_FLOOR',lowz_env,status=lowz_status)
    if(lowz_status<0.or.(lowz_status==0.and.len_trim(lowz_env)>0.and. &
         trim(lowz_env)/='0'.and.trim(lowz_env)/='1'))then
       ierr=190;initialization_ierr=ierr
       if(myid==1)write(*,*) 'ERROR: invalid RAR_STELLAR_LOWZ_TABLE_FLOOR'
       return
    endif
    lowz_table_floor_enabled=lowz_status==0.and.trim(lowz_env)=='1'
    if(lowz_table_floor_enabled)then
#ifndef RAR_POPIII
       ierr=191;initialization_ierr=ierr;lowz_table_floor_enabled=.false.
       if(myid==1)write(*,*) 'ERROR: low-Z floor requires the RAR_POPIII build'
       return
#endif
       if(nrestart/=0.or..not.yield_table%high_mass_ready.or..not.allocated(yield_table%hm_z))then
          ierr=192;initialization_ierr=ierr;lowz_table_floor_enabled=.false.
          if(myid==1)write(*,*) 'ERROR: low-Z diagnostic requires a fresh run and high-mass grid'
          return
       endif
       if(size(yield_table%hm_z)==0)then
          ierr=193;initialization_ierr=ierr;lowz_table_floor_enabled=.false.
          if(myid==1)write(*,*) 'ERROR: empty metallicity grid for low-Z diagnostic'
          return
       endif
       lowz_table_min=minval(yield_table%hm_z)
       if(.not.ieee_is_finite(lowz_table_min).or.lowz_table_min<=0d0)then
          ierr=194;initialization_ierr=ierr;lowz_table_floor_enabled=.false.
          if(myid==1)write(*,*) 'ERROR: invalid metallicity grid for low-Z diagnostic'
          return
       endif
       if(myid==1)write(*,'(a,1x,es24.16)') 'RAR_LOWZ_TABLE_FLOOR_ENABLED_V1',lowz_table_min
    endif

    ! Keep existing exact-Z, SNIa-off checkpoints readable. Extensions bind
    ! the new Z policy and EVERY consumed SNIa contract value, not just labels.
    if(lowz_table_floor_enabled)values=[values,13d0,1d0,lowz_table_min]
    if(yield_table%high_mass_linear_z)values=[values,2d0,1d0]
    if(yield_table%high_mass_version==4)values=[values,10d0,4d0,real(yield_table%hm_fate,stellar_dp)]
    if(yield_table%high_mass_version==5)values=[values,11d0,5d0, &
         real(yield_table%hm_fate,stellar_dp),real(yield_table%hm_terminal_channel,stellar_dp), &
#ifdef RAR_POPIII_Q_MPI
  ! This experiment only extends the synchronized QUMOND route. The
  ! reader has already checked schema, COMPLETE, ranks, Hilbert layout,
  ! stellar source identity, cloud widths, clocks and generation.
  logical function primordial_mpi_endpoint() result(ok)
    use poisson_commons, only: qh_mpi,qh_evolve,qh_stellar_pic,qh_cloud_ready,qh_cloud_recorded, &
         qh_checkpoint_restored,qh_checkpoint_step,qh_checkpoint_generation,qh_checkpoint_previous, &
         qh_checkpoint_sources,qumond_checkpoint_source_mode
    ok=ncpu>1.and.qh_mpi.and.qh_evolve.and.qh_stellar_pic.and.qh_cloud_ready.and. &
         cosmo.and.use_mond.and.rar_composite_birth.and.rar_early_gas_refine.and. &
         .not.rar_adaptive_birth.and..not.ic_refmap_fixed.and.sink.and. &
         qumond_checkpoint_source_mode()==127.and..not.lowz_table_floor_enabled
    if(nrestart==0)then
       ok=ok.and..not.qh_checkpoint_restored
    else
       ok=ok.and.nrestart>0.and.qh_checkpoint_restored.and.qh_cloud_recorded.and. &
            qh_checkpoint_sources==127.and.qh_checkpoint_step>0.and. &
            qh_checkpoint_previous==qh_checkpoint_step-1.and.qh_checkpoint_generation==qh_checkpoint_step
    endif
  end function primordial_mpi_endpoint
#endif

  subroutine deposit_one_star(ilevel, parent_grid, ipart, ierr)
#ifdef RAR_POPIII
    if (.not. ieee_is_finite(zp(ipart)) .or. zp(ipart) < 0.0d0) then
       call progress_abort(progress, progress_ierr)
       ierr = 49
       return
    end if
    population%birth_metallicity = zp(ipart)
    if(lowz_table_floor_enabled.and.population%birth_metallicity>0d0.and. &
         population%birth_metallicity<lowz_table_min)then
!$omp critical(rar_lowz_first_notice)
       if(myid==1.and..not.lowz_floor_notice_emitted)then
          write(*,'(a,2(1x,es24.16))') 'RAR_LOWZ_TABLE_FLOOR_APPLIED_V1',zp(ipart),lowz_table_min
          lowz_floor_notice_emitted=.true.
       endif
!$omp end critical(rar_lowz_first_notice)
       population%birth_metallicity=lowz_table_min
    endif
    population%birth_mass_fraction = 0.0d0
    population%imf_id = default_imf_id
    population%imf_mass_min = configured_imf_mass_min
    end if

    apply_ia=enable_snia
#ifdef RAR_POPIII
    if(population%birth_metallicity==p3_dispatch_metallicity)then
       apply_ia=.false.
       source_ierr=5
       primordial_allowed=nrestart==0.and. &
            (rar_adaptive_birth.or.(qh_evolve.and.qh_stellar_pic.and.qh_stellar_sources.and. &
             (ic_refmap_fixed.neqv.qh_regrid).and.(sink.eqv.qh_sink_sources).and.ncpu==1))
#ifdef RAR_POPIII_Q_MPI
       if(.not.primordial_allowed)primordial_allowed=primordial_mpi_endpoint()
#endif
       if(enable_snii.and.all(active_element).and..not.cr_enabled.and.primordial_allowed) &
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
