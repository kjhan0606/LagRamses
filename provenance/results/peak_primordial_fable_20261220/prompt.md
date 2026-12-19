Q-GOAL first. Evaluate alignment with a simulation-ready effective galaxy model with consistent mass, energy and element accounting. The specific RAR zoom goal is a matched ΛCDM vs baryon-only QUMOND comparison with stellar and AGN feedback, metal enrichment, cooling/heating, no dust or ray tracing. Q-LEAN second. Identify minimum meaningful evidence without proliferating gates. Answer in that order before technical findings. Read-only bounded plan review. No tools. Judge the proposed narrow change, list blockers and whether to proceed with an experimental test and conditions to admit it. No change of the yield physics. See excerpts and measurements below.

We verified the existing PopIII v2 source with 19 fields, thermal CPU, star/sink source mode 127, composite regridding, early gas refinement on a fresh single rank. The same mode with enriched stars already restarts on four ranks with matched mesh, star IDs, progress, time and source identity. This is rar_composite_birth, not rar_adaptive_birth. No production zoom yet. Proposed opt-in experimental build restricts new primordial admission to this fully synchronized composite cosmological route. Keep old native and serial fresh cases, reject standard or incomplete restarts, require matched cloud and source model records and exact saved step/generation/previous and number of ranks on HDF5 restart. Existing guards on CR, elements, cooling and low nonzero Z stay. Only allow in the matching branch. No global metallicity floor. Test four ranks from identical serial initial data and particle/sink widths 1/32. Compare fresh and restarted after positive returns have begun, logging immutable star ID as well as rank-local slot, comparing chronological intervals by ID and physical quantities, gas deposition ledger, global gas+stars, element receipts, forces, fields, grid topology, stellar stored progress and RNG continuation. No claims on multi-node production or long-term fidelity. If fresh MPI differs from serial due to stochastic formation, test actual per-star transactions, no assumption of identical stochastic trajectories. Evaluate limitations. Keep response within 500 words.
# First primordial ejecta on an adaptive QUMOND mesh

Grammar 1791712 repeated the [182-step experiment](../peak_pop_fresh_1791697/)
from the initial conditions and evolved 200 intervals of 0.0025.
It kept the 19-field binary, single MPI rank, solver settings, seed,
birth criterion and 1/32 source widths. Only the stop and dump steps
changed. The final output occupied 44,502,760 bytes. No backup was made.

The zero-metal prescription interpolates log lifetime against log
initial mass. The upper mass limit of 100 solar masses lies between
80 (3.012 Myr) and 120 (2.521 Myr). The resulting lifetime is
2.731012 Myr. The first positive interval ran from 2.721172 to
2.736064 Myr. The oldest stellar population reached 2.914904 Myr.

All 85 stellar particles formed at zero metallicity. The log records
8,244 primordial updates. Eight particle slots accounted for all 80
positive returns. Each particle represents a stellar population.
These counts do not measure the number of individual explosions.

| Quantity | Measured value |
|---|---:|
| Mass returned to the gas (solar masses) | 14,114,730.54 |
| Stellar source energy (erg) | 2.5923147408644297e56 |
| Gas thermal energy increment at deposition (erg) | 2.5923147408644058e56 |
| Final gas metal mass (box units) | 8.46018e-8 |
| Maximum gas plus stellar mass drift (box units) | 7.99e-15 |
| Maximum monitored field residual | 9.89e-10 |

The check joined each source and gas update by rank, level, particle
slot, target cell and age. It compared the mass lost by stars with
the gas gain, verified all 90,684 element records (including zero
transfers) and subtracted the kinetic energy of the returned gas
from the total energy increment before cooling. The thermal energy
test used a per-interval relative tolerance of 1e-7.

The dense synthetic box tests the transfer of mass and energy.
The absolute yield and energy sums depend on its artificial stellar
population. They do not predict yields for any observed galaxy.
All births remained at zero metallicity, so the experiment did not
exercise a transition to stars with small positive metallicity.
No black hole formed. The distributed and restarted composite paths
still exclude primordial returns.
# Synchronized QUMOND restart after the accounting change

Grammar 1791699 used the 19-field [build](../peak_energy_build_1791684/)
and the same two decks as [1791645](../peak_pop_restart_1791645/).
The test used four ranks, enriched gas, star formation and an
adaptive mesh. Both paths contained the same 69 stellar IDs, stellar
progress records and grid topology at step 160. The largest normalized
force and gas density differences were 5.18e-14 and 1.36e-13.

The previous step in the three snapshots was exactly one less than
the current step. All five endpoint history values in summary.json
matched exactly. Both potential energy entries are zero in this box.
This tests synchronization and field reproducibility. A zero value
on both paths cannot test the potential energy integral or establish
physical energy conservation. No primordial restart was attempted.
    if(sources_initialized.or.ierr/=0)return
    ierr = 0
    loaded_yield_table_path = ''
    loaded_yield_table_rows = 0
    snia_runtime_contract_initialized = .false.
#ifdef RAR_POPIII
    ! The checkpoint identity mechanism is defined for the user-selected
    ! source model. Do not silently run a primordial source without it.
    if(.not.user_source_model_requested())then
       ierr=195;initialization_ierr=ierr
       if(myid==1)write(*,*) 'ERROR: RAR_POPIII requires checkpointed user-selected stellar source identity'
       return
    endif
#endif
    if (enable_snia) then
       call load_snia_runtime_contract(status)
       if (status /= 0) then
          ierr = 4
          initialization_ierr = ierr
          if (myid == 1) write(*,*) &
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
    if(population%birth_metallicity==p3_dispatch_metallicity)then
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

    ! Diagnostic of this accepted transaction only. Local row copies retain
    ! the measured difference even if another thread subsequently updates it.
    ! Reception/virtual contributions still require the normal reverse exchange;
    ! these records must not be counted again as separate owner-cell sources.
    accounting_switch = ''
    call get_environment_variable('RAR_STELLAR_COMMIT_LEDGER', accounting_switch, status=accounting_status)
    if (accounting_status == 0 .and. trim(accounting_switch) == '1') then
!$omp critical(rar_stellar_commit_output)
#ifdef RAR_POPIII
       if(population%birth_metallicity==p3_dispatch_metallicity)write(*,*) 'RAR_POPIII_V1',myid,ilevel,ipart,target_cell, &
            age_code,previous_age_gyr,age_gyr,population%initial_mass,source%returned_mass,source%energy, &
            population_ledger%living_mass,population_ledger%remnant_mass
#endif
       write(*,*) 'RAR_STELLAR_COMMIT_V1', myid, ilevel, ipart, target_cell, &
            age_code, volume, particle_mass_before_code-mp_after, &
            scale_mass, scale_momentum, scale_energy, &
            (proposed_row-current_row)*volume
       do element = 1, n_stellar_elements
          ! Gross source masses are in solar masses; compare with measured
          ! extensive gas changes in code mass using the recorded conversion.
          ledger_remaining_code = source%ejected_mass(element)/scale_mass
          if(apply_ia)ledger_remaining_code = ledger_remaining_code + &
               snia_budget%ejected_mass(element)/scale_mass
          write(*,*) 'RAR_STELLAR_ELEMENT_V1', myid, ilevel, ipart, target_cell, &
               age_code, element, runtime_field_map%element_index(element), &
               ledger_remaining_code, &
               (proposed_row(runtime_field_map%element_index(element))- &
               current_row(runtime_field_map%element_index(element)))*volume
       enddo
!$omp end critical(rar_stellar_commit_output)
    end if
  if(saved_early_gas.neqv.rar_early_gas_refine)then
     if(myid==1)write(*,*) 'ERROR: RAR early gas refinement changed on restart'
     call hdf5_restart_abort
  endif
  if(saved_early_gas)then
     call hdf5_restore_header_int_checked(grp_id,'rar_early_gas_level',saved_birth_level)
     call hdf5_restore_header_dp_checked(grp_id,'rar_early_gas_cut',saved_early_cut)
     if(saved_birth_level/=rar_birth_level.or.saved_early_cut/=rar_birth_cut)call hdf5_restart_abort
  endif
  qh_requested = qumond_pic_switch('RAR_QUMOND_COMPOSITE_EVOLVE')
  extend_qumond_level = qh_requested.and.nlevelmax>nlevelmax_header
  call h5aexists_f(grp_id,'qumond_sync_schema',qh_schema_exists,hdf5_attr_status)
  if(hdf5_attr_status/=0)call hdf5_restart_abort
  if(qh_schema_exists.neqv.qh_requested)then
     if(myid==1)write(*,*) 'ERROR: QUMOND restart mode does not match the HDF5 checkpoint'
     call hdf5_restart_abort
  endif
  if(qh_requested)then
     inquire(file='output_'//trim(nchar)//'/COMPLETE',exist=checkpoint_complete)
     call hdf5_restore_header_int_checked(grp_id,'qumond_sync_schema',qh_schema)
     call hdf5_restore_header_int_checked(grp_id,'qumond_gas_only',qh_gas_only)
     call hdf5_restore_header_int_checked(grp_id,'qumond_force_enabled',qh_mond_flag)
     call hdf5_restore_header_int_checked(grp_id,'qumond_mond_type',qh_mond_type)
     call hdf5_restore_header_int_checked(grp_id,'qumond_mu_type',qh_mu_type)
     call hdf5_restore_header_dp_array_checked(grp_id,'qumond_accelerations',qh_acceleration_file,ndim+1)
     call hdf5_restore_header_int_checked(grp_id,'qumond_previous_step',qh_checkpoint_previous)
     call hdf5_restore_header_dp_checked(grp_id,'qumond_proper_time',qh_checkpoint_proper_time)
     qh_checkpoint_sources=0
     qh_checkpoint_generation=0
     if(qh_schema==2)then
        call hdf5_restore_header_int_checked(grp_id,'qumond_source_mode',qh_checkpoint_sources)
        call hdf5_restore_header_int_checked(grp_id,'qumond_source_generation',qh_checkpoint_generation)
        if(btest(qh_checkpoint_sources,5).neqv.rar_composite_birth)call hdf5_restart_abort
        if(rar_composite_birth)then
           call hdf5_restore_header_int_checked(grp_id,'qumond_birth_level',saved_birth_level)
           if(saved_birth_level/=rar_birth_level)call hdf5_restart_abort
        endif
        if(btest(qh_checkpoint_sources,3))then
           ! Cooling holdback compares against the initial particle level,
           ! even after adaptive refinement changes the highest occupied level.
           call hdf5_restore_header_int_checked(grp_id,'qumond_initial_particle_level',nlevelmax_part)
           if(nlevelmax_part<levelmin-1.or.nlevelmax_part>nlevelmax_header)then
              if(myid==1)write(*,*) 'ERROR: invalid QUMOND checkpoint particle refinement level'
              call hdf5_restart_abort
           endif
        endif
     endif
     if(.not.checkpoint_complete.or.(qh_schema/=1.and.qh_schema/=2).or..not.cosmo.or. &
          qh_gas_only/=merge(1,0,.not.(pic.or.sink.or.star)).or. &
          (btest(qh_checkpoint_sources,0).neqv.pic))then
        if(myid==1)write(*,*) 'ERROR: synchronized QUMOND checkpoint source catalogue mismatch'
        call hdf5_restart_abort
     endif
     if((btest(qh_checkpoint_sources,1).neqv.sink).or.(star.neqv.pic).or. &
          qh_checkpoint_generation/=merge(nstep_coarse,0,pic).or. &
          qh_mond_flag/=merge(1,0,use_mond).or.qh_mond_type/=mond_type.or.qh_mu_type/=mond_mu_type.or. &
          any(qh_acceleration_file/=[a0_mond,g_ext_mond]).or. &
          any(abs(requested_cosmology-[omega_m,omega_b,omega_l,h0])>1d-7*max(1d0,abs(requested_cosmology))).or. &
          nstepmax<=nstep_coarse.or.qh_checkpoint_previous/=nstep_coarse-1)then
        if(myid==1)write(*,*) 'ERROR: unsupported or mismatched synchronized QUMOND checkpoint'
        call hdf5_restart_abort
     endif
     if(extend_qumond_level.and. &
          (nx/=1.or.ny/=1.or.nz/=1.or.nlevelmax-1>MORTON_MAXBITS.or. &
           nlevelmax+1>=bit_size(1)-1.or.ndim*(nlevelmax+1)>digits(1.0_qdp)))then
        if(myid==1)write(*,*) 'ERROR: QUMOND restart extension exceeds the Morton or Hilbert key precision'
        call hdf5_restart_abort
     end if
     if(pic)call qumond_cloud_hdf5_identity(grp_id,.false.)
     qh_checkpoint_step=nstep_coarse
     qh_checkpoint_restored=.true.
  endif
    allow=status==0.and.flag=='1'
    if(status/=1.and..not.(status==0.and.(flag=='0'.or.allow)))call reject('invalid legacy opt-in')
    call parse_width('RAR_NATIVE_PARTICLE_CLOUD_WIDTH',1)
    if(qh_sink_sources)call parse_width('RAR_NATIVE_SINK_CLOUD_WIDTH',2)
    values=[qh_cloud_width,merge(1d0,0d0,allow)]
    lo=values;hi=values
#ifndef WITHOUTMPI
    if(ncpu>1)then
       call MPI_Allreduce(values,lo,3,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,info)
       if(info/=MPI_SUCCESS)call reject('MPI minimum')
       call MPI_Allreduce(values,hi,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,info)
       if(info/=MPI_SUCCESS)call reject('MPI maximum')
    endif
#endif
    if(any(lo/=hi))call reject('inconsistent rank settings')
    if(qh_checkpoint_restored.and..not.qh_cloud_recorded)then
       ! Absence of live bodies alone cannot authorize a silent width change.
       if(.not.allow)call reject('legacy checkpoint lacks cloud metadata')
       if(npart/=0.or.nstar_tot/=0.or.nsink/=0.or.nindsink/=0)call reject('legacy nonempty roster')
       if(qh_checkpoint_sources/=63.and.qh_checkpoint_sources/=127)call reject('legacy source mode')
       ! The launcher verifies SHA256 against the immutable run manifests.
       open(newunit=unit,file='verified_empty_cloud.txt',status='old',action='read',iostat=ios)
       if(ios/=0)call reject('missing legacy receipt')
       mode=-1;step=-1;ranks=-1;epoch=-1;clock=huge(1d0);digest=''
       read(unit,*,iostat=ios)mode,step,ranks,epoch,clock,qh_cloud_saved,digest
       close(unit)
       if(ios/=0.or.mode/=qh_checkpoint_sources.or.step/=nstep_coarse.or.ranks/=ncpu.or. &
            epoch/=aexp.or.clock/=t.or.len_trim(digest)/=64.or.verify(trim(digest),'0123456789abcdef')/=0) &
            call reject('legacy receipt mismatch')
       if(myid==1)write(*,*)'RAR_QUMOND_LEGACY_EMPTY_V1 ',trim(digest)
    else if(allow)then
       call reject('legacy opt-in without legacy checkpoint')
    endif
    if(qh_checkpoint_restored)then
       if(any(.not.ieee_is_finite(qh_cloud_saved)).or.any(qh_cloud_saved/=qh_cloud_width)) &
            call reject('checkpoint width mismatch')
    endif
    qh_cloud_ready=.true.
    if(myid==1)write(*,'(A,2(1X,ES26.17E3))')'RAR_QUMOND_CLOUD_V1 CUBE_TOPHAT COMOVING_CODE',qh_cloud_width
  contains
         call fail('HDF5 checkpoint requires a completed synchronized QUMOND step')
    generation=source_generation
  end subroutine qumond_check_checkpoint

  subroutine qumond_evolution_begin()
    real(dp)::dt,amax,old_dt,width
    integer::lev,status,ios
    integer(i8b)::leaves
    character(len=80)::env,filename
    if(.not.qh_evolve.or.evolution_open)call fail('invalid evolution begin phase')
    if(qh_checkpoint_restored.and.published_epoch<0)then
       if(nstep_coarse/=qh_checkpoint_step.or. &
            abs(texp-qh_checkpoint_proper_time)>32d0*spacing(max(1d0,abs(texp)))) &
            call fail('restored QUMOND clock does not match the checkpoint')
       if(qumond_checkpoint_source_mode()/=qh_checkpoint_sources) &
            call fail('restored QUMOND source switches differ from the checkpoint')
       source_generation=qh_checkpoint_generation
       if(qh_mpi.and.qh_stellar_pic)call virtual_tree_fine(levelmin)
       if(qh_sink_sources)call native_sinks_sync_clouds(.true.)
