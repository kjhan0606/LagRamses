# Design review: bounded Pop III restart experiment

Q-GOAL first: is this step necessary for the approved LCDM versus QUMOND zoom programme with cooling, metals, stellar/AGN feedback and no dust or RT? Q-LEAN second: give the smallest test that changes the practical decision, avoiding a validation campaign. Then evaluate the proposed design and identify hidden invariants, data compatibility, numerical and bookkeeping stop conditions, and precisely what the result could establish. Review only these excerpts; no repository or tools access, and do not claim to execute code.

Existing small primordial LCDM+gas fixture, 1 rank, zero metallicity, 1 loaded sink, recorded a single 44,328,808-byte HDF5 snapshot at a=0.02720756 coarse step 3 with 75 primordial stars whose mp0>0 and committed indtab>0. It has hydro uold_18 and other fields, sink tables, ptypep, metallicity, tpp, mp0, indtab and stellar_source_model_values. Its original binary used the existing RAR_POPIII source and experimental opt-in sink tree; continuous nstepmax=4 completed. Attempted restart was rejected at input validation because rar_birth_map_valid requires nrestart==0; the existing clean_stop returned 0. The source also requires nrestart==0 for Pop III, a second guard not reached. The currently running QUMOND and baryon-only controls use a different composite path and lack RAR_POPIII, and are not being altered.

Candidate: do not alter defaults. Make a new isolated CPU test-only build whose compile-time flag allows nrestart>0 ONLY for .not.use_mond, rar_adaptive_birth, and otherwise identical selection rules; in the stellar source permit RAR_POPIII after restart only for that same restricted branch. Explicitly disallow the separately experimental low-Z source floor and preserve its existing fresh-run guard. Start with exact same executable/compiler/namelist/one rank, no other physics changes. Reuse existing snapshot for a resumed leg; compare with continuous reference at a matched output. Assume snapshots are one per trajectory and bounded ~100 MiB total, reserve 512 MiB, no backups; no deleting existing outputs. Check source model identity, tracer values and mass accounting, stars by persistent ID including mp, mp0, tpp, metallicity, indtab and positions, sinks/AGN state, and gas fields. Report differences instead of claiming bitwise equality. Step-based star RNG uses cell position and nstep; investigate restoration of nstep and proper time. The hardcoded module branch is an experimental compile-time guard and cannot be promoted without further MPI, cosmological and new-seeding tests. Is this design logically sufficient to try, which exact restrictions/invariants are missing, and how should the reference be staged to avoid output schedules altering timesteps?

## Prior observation
# Primordial-star checkpoint: current restart admission

Grammar job 1766951 completed a small continuous zero-metallicity CDM+gas calculation with Pop III enabled and wrote one HDF5 checkpoint at scale factor 0.02720756, step 3. The checkpoint contains 75 primordial star particles with positive initial mass and committed progress; its HDF5 data file is 44,328,808 bytes. The first job's follow-up inspection failed because it incorrectly looked for dataset `zp`; the actual HDF5 dataset is named `metallicity`. The file was preserved.

Grammar job 1766957 reused that exact checkpoint and the same executable. Its intended test was the Pop III `nrestart==0` guard, but execution was rejected earlier during namelist validation: the adaptive birth-map rule `rar_birth_map_valid()` explicitly requires `nrestart==0`. No Pop III source evaluation occurred. The program printed an error and aborted initialization, yet the Slurm step returned exit status 0 via the existing legacy shutdown routine; the batch harness therefore correctly marked the test FAILED. The source-level Pop III restart restriction still exists, but error code 55 was **not** observed in this experiment. Both restrictions require resolution and replay validation before a primordial-star checkpoint can be considered restartable.

The no-overwrite checkpoint and continuous/restart logs remain under `/gpfs/kjhan/RAR_QUMOND/runs/g434_popiii_restart_control_1766951` and `/gpfs/kjhan/RAR_QUMOND/runs/g434_popiii_restart_replay_1766957`. The experiment created one intended small snapshot and no backups. The scripts were corrected after the runs to describe and detect the earlier birth-map rejection rather than claim a source-level result.


## Birth selection guard
```fortran
  pure logical function rar_birth_map_valid()
    ! read_hydro_params sees the raw IC and mass arrays before the level shift.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: ninput,finest,parents
    real(dp) :: dm_mass
    rar_birth_map_valid=ic_refmap_fixed.and.ivar_refine==0
    if(.not.rar_adaptive_birth)return
    rar_birth_map_valid=.false.
    if(ic_refmap_fixed.or.ivar_refine/=18.or.filetype/='grafic'.or..not.poisson)return
    if(gpu_particle.or.gpu_poisson.or.gpu_fft.or.void_refine.or.void_web_refine)return
    if(use_fdm.or.use_neutrino.or.sidm.or.use_mond.or.nrestart/=0)return
    if(.not.all(ieee_is_finite([omega_b,omega_m,mass_cut_refine,var_cut_refine,rar_birth_cut])))return
    if(omega_b<=0._dp.or.omega_m<=omega_b)return
    if(var_cut_refine/=0.5_dp.or.rar_birth_cut<var_cut_refine)return
    parents=nlevelmax-levelmin
    ninput=count(initfile/=' ')
    if(levelmin<1.or.nlevelmax>MAXLEVEL.or.ninput<2.or.ninput>parents)return
    if(any(initfile(:ninput)==' '))return
    if(.not.all(ieee_is_finite(m_refine(:parents))))return
    if(any(m_refine(:parents)<=0._dp))return
    finest=levelmin+ninput-1
    if(rar_birth_level<finest)return
    dm_mass=(1._dp-omega_b/omega_m)*0.5_dp**(3*finest)
    if(dm_mass<=0._dp.or.mass_cut_refine<=dm_mass.or.mass_cut_refine>8._dp*dm_mass)return
    rar_birth_map_valid=.true.
  end function rar_birth_map_valid


```

## Stellar source selection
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
         generic_remaining_code, particle_mass_scal
```

## Clock initialization
```fortran
subroutine init_time
  use poisson_commons, only: qumond_prepare_empty_pic,qh_checkpoint_restored, &
       qh_checkpoint_proper_time,qumond_history_abort
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use amr_commons
  use hydro_commons
  use pm_commons
  use cooling_module
  use dust_mass_physics, only: dust_mass_enabled,dust_cooling
#ifdef RT
  use rt_cooling_module
#endif
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::i,Nmodel,info_diag
  real(kind=8)::T2_sim
#ifdef grackle
  integer:: iresult, initialize_grackle, UVbackground
  real(kind=8)::density_units,length_units,time_units,velocity_units,temperature_units,a_units=1.0,a_value=1.0
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  logical::file_exists
#endif

  call qumond_prepare_empty_pic()
  if(nrestart==0)then
     if(cosmo)then
        ! Get cosmological parameters from input files
        call init_cosmo
     else
        ! Get parameters from input files
        if(initfile(levelmin).ne.' '.and.filetype.eq.'grafic')then
           call init_file
        endif
        t=0.0
        aexp=1.0
     end if
  end if

  if(cosmo)then

     ! Allocate look-up tables
     n_frw=1000
     allocate(aexp_frw(0:n_frw),hexp_frw(0:n_frw))
     allocate(tau_frw(0:n_frw),t_frw(0:n_frw))

     ! Compute Friedman model look up table
     if(myid==1)write(*,*)'Computing Friedman model'
     call friedman(dble(omega_m),dble(omega_l),dble(omega_k), &
          & 1.d-6,dble(aexp_ini), &
          & aexp_frw,hexp_frw,tau_frw,t_frw,n_frw,dble(w0),dble(wa))

     ! Compute initial conformal time                                    
     ! Find neighboring expansion factors                                  
     i=1                                                                   
     do while(aexp_frw(i)>aexp.and.i<n_frw)                                
        i=i+1                                                              
     end do                                                                
     ! Interploate time                                                    
     if(nrestart==0)then                                                   
        t=tau_frw(i)*(aexp-aexp_frw(i-1))/(aexp_frw(i)-aexp_frw(i-1))+ &   
             & tau_frw(i-1)*(aexp-aexp_frw(i))/(aexp_frw(i-1)-aexp_frw(i)) 
        aexp=aexp_frw(i)*(t-tau_frw(i-1))/(tau_frw(i)-tau_frw(i-1))+ &     
             & aexp_frw(i-1)*(t-tau_frw(i))/(tau_frw(i-1)-tau_frw(i))      
        hexp=hexp_frw(i)*(t-tau_frw(i-1))/(tau_frw(i)-tau_frw(i-1))+ &     
             & hexp_frw(i-1)*(t-tau_frw(i))/(tau_frw(i-1)-tau_frw(i))      
     end if                                                                
     texp=t_frw(i)*(t-tau_frw(i-1))/(tau_frw(i)-tau_frw(i-1))+ &           
          & t_frw(i-1)*(t-tau_frw(i))/(tau_frw(i-1)-tau_frw(i))            
  else                                                                     
     texp=t                                                                
  end if                                                                   

  if(qh_checkpoint_restored)then
     if(.not.ieee_is_finite(qh_checkpoint_proper_time).or. &
          abs(texp-qh_checkpoint_proper_time)>32d0*spacing(max(1d0,abs(texp))))then
        if(myid==1)write(*,*) 'ERROR: reconstructed proper time differs from the QUMOND checkpoint'
        call qumond_history_abort()
     endif
     texp=qh_checkpoint_proper_time
  endif

  ! Initialize cooling model

#ifdef grackle
  if(myid==1)write(*,*)'Grackle: Computing cooling model'
  INQUIRE(FILE=grackle_data_file,EXIST=file_exists) 
  if(.not.file_exists) then 
     if(myid==1) write(*,*) TRIM(grackle_data_file)," not found"
     call clean_stop
  endif
  UVbackground = grackle_UVbackground
  if(cosmo) then
     grackle_comoving_coordinates = 1
     a_value = aexp
     ! Reonization redshift has to be later than starting redshift
     z_reion=min(1./(1.1*aexp_ini)-1.,z_reion)
     ! Turn on UV background only after z_reion
     if(1.D0/aexp-1.D0.lt.z_reion) then
        UVbackground = 1
        grackle_UVbackground_on = .true.
     else
        UVbackground = 0
        grackle_UVbackground_on = .false.
     endif
     ! Approximate initial temperature
     T2_start=1.356d-2/aexp_ini**2
     if(nrestart==0)then
        if(myid==1)write(*,*)'Starting with T/mu (K) = ',T2_start
     end if
  endif
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  density_units=scale_d
  length_units=scale_l
  time_units=scale_t
  velocity_units=scale_v
  ! Initialize the Grackle data
   iresult = initialize_grackle(                                &
     &     grackle_comoving_coordinates,                        &
     &     density_units, length_units,                         &
     &     time_units, velocity_units,                          &
     &     a_units, a_value,                                    &
     &     use_grackle, grackle_with_radiative_cooling,         &
     &     TRIM(grackle_data_file),                             &
     &     grackle_primordial_chemistry, grackle_metal_cooling, &
     &     UVbackground, grackle_h2_on_dust,            &
     &     grackle_cmb_temperature_floor, gamma) 
#else
  if(cooling.and..not.(neq_chem.or.rt))then
     if(myid==1)write(*,*)'Computing cooling model'
     call flush(6)
#ifndef WITHOUTMPI
     ! Diagnostic: verify all ranks reach cooling model
     call MPI_BARRIER(MPI_COMM_WORLD,info_diag)
     if(myid==1)write(*,*)'Diagnostic: all ranks at cooling model barrier'
     call flush(6)
#endif
     Nmodel=-1
     if(.not. haardt_madau)then
        Nmodel=2
     endif
     if(cosmo)then
        ! Reonization redshift has to be later than starting redshift
        z_reion=min(1./(1.1*aexp_ini)-1.,z_reion)
        call set_model(Nmodel,dble(J21*1d-21),-1.0d0,dble(a_spec),-1.0d0,dble(z_reion), &
             & -1,2, &
             & dble(h0/100.),dble(omega_b),dble(omega_m),dble(omega_l), &
             & dble(aexp_ini),T2_sim)
        T2_start=T2_sim
        if(nrestart==0)then
           if(myid==1)write(*,*)'Starting with T/mu (K) = ',T2_start
        end if
     else
        call set_model(Nmodel,dble(J21*1d-21),-1.0d0,dble(a_spec),-1.0d0,dble(z_reion), &
             & -1,2, &
             & dble(70./100.),dble(0.04),dble(0.3),dble(0.7), &
             & dble(aexp_ini),T2_sim)
        ! J21=0 otherwise leaves a residual UV/electron floor. The admitted
        ! isolated dust comparison uses SNRT radiation, not that background.
        if(dust_mass_enabled.and.trim(dust_cooling)/='none')then
           J0min=0d0
           J0min_ref=0d0
        endif
     endif
  end if
#endif
#ifdef RT
  if(neq_chem.or.rt) then
     if(myid==1)write(*,*)'Computing thermochemistry model'
     Nmodel=-1
     if(.not. haardt_madau)then
        Nmodel=2
     endif
     if(cosmo)then
        ! Reonization redshift has to be later than starting redshift
        z_reion=min(1./(1.1*aexp_ini)-1.,z_reion)
        call rt_set_model(Nmodel,dble(J21*1d-21),-1.0d0,dble(a_spec),-1.0d0,dble(z_reion), &
             & -1,2, &
             & dble(h0/100.),dble(omega_b),dble(omega_m),dble(omega_l), &
             & dble(aexp_ini),T2_sim)
        T2_start=T2_sim
        if(nrestart==0)then
           if(myid==1)write(*,*)'Starting with T/mu (K) = ',T2_start
        end if
     else
        call rt_set_model(Nmodel,dble(J21*1d-21),-1.0d0,dble(a_spec),-1.0d0,dble(z_reion), &
             & -1,2, &
             & dble(70./100.),dble(0.04),dble(0.3),dble(0.7), &
             & dble(aexp_ini),T2_sim)
     endif
  end if
#endif

end subroutine init_time

subroutine init_file
  use amr_commons
  use hydro_commons
  use pm_commons
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'  
#endif
  !------------------------------------------------------
  ! Read geometrical parameters in the initial condition files.
  ! Initial conditions are supposed to be made by 
  ! Bertschinger's grafic version 2.0 code.
  !------------------------------------------------------
  integer:: ilevel,nx_loc,ny_loc,nz_loc
  real(sp)::dxini0,xoff10,xoff20,xoff30,astart0,omega_m0,omega_l0,h00
  character(LEN=80)::filename
  logical::ok
  integer,parameter::tag=1116
  integer::dummy_io,info2
  
  if(verbose)write(*,*)'Entering init_file'

  ! Reading initial conditions parameters only


  nlevelmax_part=levelmin-1
  do ilevel=levelmin,nlevelmax
     if(initfile(ilevel).ne.' ')then
        filename=TRIM(initfile(ilevel))//'/ic_d'

        ! Wait for the token
#ifndef WITHOUTMPI
        if(IOGROUPSIZE>0) then
           if (mod(myid-1,IOGROUPSIZE)/=0) then
              call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag,&
                   & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
           end if
        endif
#endif
        INQUIRE(file=filename,exist=ok)
        if(.not.ok)then
           if(myid==1)then
              write(*,*)'File '//TRIM(filename)//' does not exist'
           end if
           call clean_stop
        end if
        open(10,file=filename,form='unformatted')
        if(myid==1)write(*,*)'Reading file '//TRIM(filename)
        rewind 10
        read(10)n1(ilevel),n2(ilevel),n3(ilevel),dxini0 &
             & ,xoff10,xoff20,xoff30 &
             & ,astart0,omega_m0,omega_l0,h00
        close(10)

        ! Send the token
#ifndef WITHOUTMPI
        if(IOGROUPSIZE>0) then
           if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
              dummy_io=1
              call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tag, &
                   & MPI_COMM_WORLD,info2)
           end if
        endif
#endif
        


        dxini(ilevel)=dxini0
        xoff1(ilevel)=xoff10
        xoff2(ilevel)=xoff20
        xoff3(ilevel)=xoff30
        nlevelmax_part=nlevelmax_part+1
     endif
  end do


  ! Check compatibility with run parameters
  nx_loc=icoarse_max-icoarse_min+1
  ny_loc=jcoarse_max-jcoarse_min+1
  nz_loc=kcoarse_max-kcoarse_min+1
  if(         nx_loc.ne.n1(levelmin)/2**levelmin &
 
```

## Backup relevant fields, symbol excerpts
```fortran
subroutine backup_header_hdf5()
  use amr_commons
  use poisson_commons, only: qh_evolve,qumond_checkpoint_source_mode
  use qumond_composite_runtime, only: qumond_check_checkpoint
  use hydro_commons
#ifdef DUST_LIVE
  use hydro_parameters, only: idust, idust_energy
#endif
  use hydro_parameters, only: gamma
  use pm_commons
  use ramses_hdf5_io
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer(HID_T) :: grp_id
  integer :: generation

  call hdf5_create_group('/header', grp_id)
  if(qh_evolve)then
     call qumond_check_checkpoint(generation)
     call hdf5_write_attr_int(grp_id, 'qumond_sync_schema', 2)
     call hdf5_write_attr_int(grp_id, 'qumond_source_mode', qumond_checkpoint_source_mode())
     call hdf5_write_attr_int(grp_id, 'qumond_source_generation', generation)
     call hdf5_write_attr_int(grp_id, 'qumond_initial_particle_level', nlevelmax_part)
     call hdf5_write_attr_int(grp_id, 'qumond_previous_step', nstep_coarse_old)
     call hdf5_write_attr_int(grp_id, 'qumond_gas_only', merge(1,0,.not.(pic.or.sink.or.star)))
     call hdf5_write_attr_int(grp_id, 'qumond_force_enabled', merge(1,0,use_mond))
     call hdf5_write_attr_int(grp_id, 'qumond_mond_type', mond_type)
     call hdf5_write_attr_int(grp_id, 'qumond_mu_type', mond_mu_type)
     call hdf5_write_attr_1d_dp(grp_id, 'qumond_accelerations', [a0_mond,g_ext_mond], ndim+1)
     call hdf5_write_attr_dp(grp_id, 'qumond_proper_time', texp)
  endif
  call cosmic_ray_hdf5_identity(grp_id,.true.)
  call dust_mass_hdf5_identity(grp_id,.true.)
  call bimond_hdf5_identity(grp_id,.true.)

  ! Grid parameters
  call hdf5_write_attr_int(grp_id, 'ncpu', ncpu)
  call hdf5_write_attr_int(grp_id, 'ndim', ndim)
  call hdf5_write_attr_int(grp_id, 'nx', nx)
  call hdf5_write_attr_int(grp_id, 'ny', ny)
  call hdf5_write_attr_int(grp_id, 'nz', nz)
  call hdf5_write_attr_int(grp_id, 'nlevelmax', nlevelmax)
  call hdf5_write_attr_int(grp_id, 'ngridmax', ngridmax)
  call hdf5_write_attr_int(grp_id, 'nboundary', nboundary)
  call hdf5_write_attr_int(grp_id, 'ncoarse', ncoarse)
  call hdf5_write_attr_int(grp_id, 'ngrid_current', ngrid_current)
  call hdf5_write_attr_dp(grp_id, 'boxlen', boxlen)

  ! Hydro
  call hdf5_write_attr_int(grp_id, 'nvar', nvar)
#ifdef SOLVERmhd
  call hdf5_write_attr_int(grp_id, 'mhd_ct_layout', 1)
  call hdf5_write_attr_int(grp_id, 'nvar_all', nvar_all)
#endif
#ifdef DUST_LIVE
  call hdf5_write_attr_int(grp_id, 'dust_mass_field_index', idust)
  call hdf5_write_attr_int(grp_id, 'dust_energy_field_index', idust_energy)
#endif
  call hdf5_write_attr_dp(grp_id, 'gamma', gamma)

  ! Time
  call hdf5_write_attr_dp(grp_id, 'time', t)
  call hdf5_write_attr_int(grp_id, 'nstep', nstep)
  call hdf5_write_attr_int(grp_id, 'nstep_coarse', nstep_coarse)
  call hdf5_write_attr_int(grp_id, 'noutput', noutput)
  call hdf5_write_attr_int(grp_id, 'iout', iout)
  call hdf5_write_attr_int(grp_id, 'ifout', ifout)
  call hdf5_write_attr_1d_dp(grp_id, 'tout', tout, noutput)
  call hdf5_write_attr_1d_dp(grp_id, 'aout', aout, noutput)
  call hdf5_write_attr_1d_dp(grp_id, 'dtold', dtold, nlevelmax)
  call hdf5_write_attr_1d_dp(grp_id, 'dtnew', dtnew, nlevelmax)

  ! Cosmology
  call hdf5_write_attr_dp(grp_id, 'const', const)
  call hdf5_write_attr_dp(grp_id, 'mass_tot_0', mass_tot_0)
  call hdf5_write_attr_dp(grp_id, 'rho_tot', rho_tot)
  call hdf5_write_attr_dp(grp_id, 'omega_m', omega_m)
  call hdf5_write_attr_dp(grp_id, 'omega_l', omega_l)
  call hdf5_write_attr_dp(grp_id, 'omega_k', omega_k)
  call hdf5_write_attr_dp(grp_id, 'omega_b', omega_b)
  call hdf5_write_attr_dp(grp_id, 'h0', h0)
  call hdf5_write_attr_dp(grp_id, 'aexp_ini', aexp_ini)
  call hdf5_write_attr_dp(grp_id, 'boxlen_ini', boxlen_ini)
  call hdf5_write_attr_dp(grp_id, 'aexp', aexp)
  call hdf5_write_attr_dp(grp_id, 'hexp', hexp)
  call hdf5_write_attr_dp(grp_id, 'aexp_old', aexp_old)
  call hdf5_write_attr_dp(grp_id, 'epot_tot_int', epot_tot_int)
  call hdf5_write_attr_dp(grp_id, 'epot_tot_old', epot_tot_old)
  call hdf5_write_attr_dp(grp_id, 'mass_sph', mass_sph)

  ! Ordering
  call hdf5_write_attr_string(grp_id, 'ordering', ordering)

  ! Flags
  call hdf5_write_attr_int(grp_id, 'levelmin', levelmin)

  call hdf5_close_group(grp_id)

end subroutine backup_header_hdf5

!###########################################################################
! AMR tree: coarse grid + per-level grid data
! Each level stores: xg, son_flag, cpu_map, ngrid_per_cpu
!###########################################################################
subroutine backup_amr_hdf5()
  use amr_commons
  use ksection
  use ramses_hdf5_io
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer :: ilevel, i, igrid, ind, idim, info
  integer :: ngrid_loc, ncache, nlevelmax_file
  integer, allocatable :: ngrid_all(:)
  integer(i8b) :: ngrid_total, offset_grid
  integer(i8b) :: ncells_total, offset_cells
  integer, allocatable :: son_flag_buf(:), cpu_map_buf(:)
  real(dp), allocatable :: xg_buf(:)
  integer(HID_T) :: grp_id, lvl_grp_id
  character(len=40) :: grp_name
  character(len=10) :: lvl_str

  allocate(ngrid_all(ncpu))

  ! Write coarse-level data (all ranks write their portion)
  call hdf5_create_group('/coarse', grp_id)
  call hdf5_write_dataset_1d_int(grp_id, 'son', son(1:ncoarse), ncoarse, &
       int(0, i8b), int(ncoarse, i8b))
  call hdf5_write_dataset_1d_int(grp_id, 'cpu_map', cpu_map(1:ncoarse), ncoarse, &
       int(0, i8b), int(ncoarse, i8b))
  call hdf5_write_dataset_1d_int(grp_id, 'flag1', flag1(1:ncoarse), ncoarse, &
       int(0, i8b), int(ncoarse, i8b))
  call hdf5_close_group(grp_id)

  ! Write domain decomposition info
  call hdf5_create_group('/domain', grp_id)
  call hdf5_write_attr_string(grp_id, 'ordering', ordering)
  if(ordering=='bisection') then
     ! Store bisection tree info (serial from rank 0)
     call hdf5_write_dataset_serial_dp(grp_id, 'bisec_wall', bisec_wall, nbinodes, myid)
  else if(ordering=='ksection') then
     call hdf5_write_attr_int(grp_id, 'nksec_levels', nksec_levels)
     call hdf5_write_attr_int(grp_id, 'ksec_kmax', ksec_kmax)
     call hdf5_write_attr_int(grp_id, 'ksec_nbinodes', ksec_nbinodes)
     call hdf5_write_dataset_serial_int(grp_id, 'ksec_factor', ksec_factor, nksec_levels, myid)
     call hdf5_write_dataset_serial_int(grp_id, 'ksec_dir', ksec_dir, nksec_levels, myid)
     call hdf5_write_dataset_serial_int(grp_id, 'ksec_indx', ksec_indx, ksec_nbinodes, myid)
     ! Flatten 2D 
o
  call hdf5_write_dataset_1d_int8(grp_id, 'identity', &
       ibuf8, npart_loc, offset_part, npart_total)

  ! Level
  ipart = 0
  do i = 1, npartmax
     if(levelp(i) > 0) then
        ipart = ipart + 1
        ibuf(ipart) = levelp(i)
     end if
  end do
  call hdf5_write_dataset_1d_int(grp_id, 'levelp', &
       ibuf, npart_loc, offset_part, npart_total)

  ! Particle type (stored as int4 for simplicity)
  ipart = 0
  do i = 1, npartmax
     if(levelp(i) > 0) then
        ipart = ipart + 1
        ibuf(ipart) = int(ptypep(i))
     end if
  end do
  call hdf5_write_dataset_1d_int(grp_id, 'ptypep', &
       ibuf, npart_loc, offset_part, npart_total)

  ! Birth epoch (tp) and metallicity (zp)
  if(star .or. sink) then
     ! HDF5 stellar state schema 1 is the first payload that preserves the
     ! binary-restart-equivalent stellar release state.  The three arrays
     ! below are packed in exactly the same active-particle order as every
     ! other particle dataset in this group.
     call hdf5_write_attr_int(grp_id, 'stellar_state_schema_version', &
          stellar_hdf5_state_schema_version)

     ipart = 0
     do i = 1, npartmax
        if(levelp(i) > 0) then
           ipart = ipart + 1
           dbuf(ipart) = tp(i)
        end if
     end do
     call hdf5_write_dataset_1d_dp(grp_id, 'birth_epoch', &
          dbuf, npart_loc, offset_part, npart_total)

     if(metal) then
        ipart = 0
        do i = 1, npartmax
           if(levelp(i) > 0) then
              ipart = ipart + 1
              dbuf(ipart) = zp(i)
           end if
        end do
        call hdf5_write_dataset_1d_dp(grp_id, 'metallicity', &
             dbuf, npart_loc, offset_part, npart_total)
     end if

     ! Stellar population formation time, initial mass, and cumulative
     ! release cursor.  These are not derivable from birth_epoch/mass after
     ! a restart and therefore must be persisted bitwise.
     ipart = 0
     do i = 1, npartmax
        if(levelp(i) > 0) then
           ipart = ipart + 1
           dbuf(ipart) = tpp(i)
        end if
     end do
     call hdf5_write_dataset_1d_dp(grp_id, 'tpp', &
          dbuf, npart_loc, offset_part, npart_total)

     ipart = 0
     do i = 1, npartmax
        if(levelp(i) > 0) then
           ipart = ipart + 1
           dbuf(ipart) = mp0(i)
        end if
     end do
     call hdf5_write_dataset_1d_dp(grp_id, 'mp0', &
          dbuf, npart_loc, offset_part, npart_total)

     ipart = 0
     do i = 1, npartmax
        if(levelp(i) > 0) then
           ipart = ipart + 1
           dbuf(ipart) = indtab(i)
        end if
     end do
     call hdf5_write_dataset_1d_dp(grp_id, 'indtab', &
          dbuf, npart_loc, offset_part, npart_total)
  end if

  ! Atomic Dark Matter: dark internal energy
  if(use_adm) then
     ipart = 0
     do i = 1, npartmax
        if(levelp(i) > 0) then
           ipart = ipart + 1
           dbuf(ipart) = edp(i)
        end if
     end do
     call hdf5_write_dataset_1d_dp(grp_id, 'dark_energy_int', &
          dbuf, npart_loc, offset_part, npart_total)

     ! Non-equilibrium dark-H2 nucleus fraction (Phase 2)
     ipart = 0
     do i = 1, npartmax
        if(levelp(i) > 0) then
           ipart = ipart + 1
           dbuf(ipart) = xh2p(i)
        end if
     end do
     call hdf5_write_dataset_1d_dp(grp_id, 'dark_h2_frac', &
          dbuf, npart_loc, offset_part, npart_total)
  end if

  deallocate(dbuf, ibuf8, ibuf)
  call hdf5_close_group(grp_id)
  deallocate(npart_all)

end subroutine backup_part_hdf5

!###########################################################################
! Sinks: rank 0 only write
!###########################################################################
subroutine backup_sink_hdf5()
  use amr_commons
  use amr_parameters, only: radiation_transport
  use pm_commons
  use snrt_agn_efficiency, only: snrt_agn_model, snrt_transport_selected
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use ramses_hdf5_io
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer :: idim, ilevel, pending_status, pending_status_all, info
  integer(HID_T) :: grp_id
  real(dp), allocatable :: dbuf(:), stat_global(:)
  integer, allocatable :: ibuf(:)
  character(len=10) :: dstr
  character(len=24),parameter :: pending_names(4)=[character(len=24):: &
       'agn_heat_pending_erg','agn_jet_pending_erg','agn_loading_pending_mass','agn_deferred_pending_erg']

  pending_status=0
  if(nsink<0.or.nsink>nsinkmax)pending_status=1
  if(nsink>0.and.pending_status==0)then
     if(.not.allocated(agn_pending_erg).or..not.allocated(agn_m
```

## Restore headers excerpt
```fortran
header (time, cosmology, nstep, etc.)
  !=====================================================
  call hdf5_open_group('/header', grp_id)
  call cosmic_ray_hdf5_identity(grp_id,.false.)
  call dust_mass_hdf5_identity(grp_id,.false.)
  call bimond_hdf5_identity(grp_id,.false.)
  call hdf5_read_attr_int_checked(grp_id, 'ncpu', ncpu_file, hdf5_attr_status)
  call MPI_Allreduce(hdf5_attr_status, hdf5_attr_status_all, 1, MPI_INTEGER, &
       MPI_MAX, MPI_COMM_WORLD, info)
  if(hdf5_attr_status_all /= 0 .or. ncpu_file <= 0) then
     if(myid==1) write(*,*) 'ERROR: failed checked HDF5 read for header/ncpu status=', &
          hdf5_attr_status_all
     call hdf5_restart_abort
  end if
  nlevelmax_header = 0
  call hdf5_read_attr_int_checked(grp_id, 'nlevelmax', nlevelmax_header, hdf5_attr_status)
  call MPI_Allreduce(hdf5_attr_status, hdf5_attr_status_all, 1, MPI_INTEGER, &
       MPI_MAX, MPI_COMM_WORLD, info)
  if(hdf5_attr_status_all /= 0 .or. nlevelmax_header < 1) then
     if(myid==1) write(*,*) 'ERROR: failed checked HDF5 read for header/nlevelmax status=', &
          hdf5_attr_status_all
     call hdf5_restart_abort
  end if
  if(nlevelmax_header>nlevelmax) then
     if(myid==1) write(*,'(A,I4,A,I4)') &
          ' HDF5 restart level guard: checkpoint levelmax=', nlevelmax_header, &
          ' exceeds requested levelmax=', nlevelmax
     call hdf5_close_group(grp_id)
     call hdf5_close_file()
     call clean_stop
  end if
  call hdf5_restore_header_dp_checked(grp_id, 'time', t)
  call hdf5_restore_header_int_checked(grp_id, 'nstep', nstep)
  call hdf5_restore_header_int_checked(grp_id, 'nstep_coarse', nstep_coarse)
  ! Output scheduling (noutput/tout/aout) is set by the namelist.
  ! Only restore the output counters (iout/ifout) from the file.  The stored
  ! tout/aout arrays are deliberately not read: the namelist is authoritative
  ! and a corrupt noutput attribute must not control an allocation or HDF5
  ! attribute read length for values that are immediately discarded.
  block
    call hdf5_restore_header_int_checked(grp_id, 'iout', iout)
    call hdf5_restore_header_int_checked(grp_id, 'ifout', ifout)
  end block
  block
     real(dp), allocatable :: dtold_file(:), dtnew_file(:)
     allocate(dtold_file(nlevelmax_header), dtnew_file(nlevelmax_header))
     call hdf5_restore_header_dp_array_checked(grp_id, 'dtold', dtold_file, &
          nlevelmax_header)
     call hdf5_restore_header_dp_array_checked(grp_id, 'dtnew', dtnew_file, &
          nlevelmax_header)
     dtold = 0.0d0
     dtnew = 0.0d0
     dtold(1:nlevelmax_header) = dtold_file
     dtnew(1:nlevelmax_header) = dtnew_file
     deallocate(dtold_file, dtnew_file)
  end block
  call hdf5_restore_header_dp_checked(grp_id, 'const', const)
  call hdf5_restore_header_dp_checked(grp_id, 'mass_tot_0', mass_tot_0)
  call hdf5_restore_header_dp_checked(grp_id, 'rho_tot', rho_tot)
  requested_cosmology = [omega_m,omega_b,omega_l,h0]
  call hdf5_restore_header_dp_checked(grp_id, 'omega_m', omega_m)
  call hdf5_restore_header_dp_checked(grp_id, 'omega_l', omega_l)
  call hdf5_restore_header_dp_checked(grp_id, 'omega_k', omega_k)
  call hdf5_restore_header_dp_checked(grp_id, 'omega_b', omega_b)
  call hdf5_restore_header_dp_checked(grp_id, 'h0', h0)
  call hdf5_restore_header_dp_checked(grp_id, 'aexp_ini', aexp_ini)
  call hdf5_restore_header_dp_checked(grp_id, 'boxlen_ini', boxlen_ini)
  call hdf5_restore_header_dp_checked(grp_id, 'aexp', aexp)
  call hdf5_restore_header_dp_checked(grp_id, 'hexp', hexp)
  call hdf5_restore_header_dp_checked(grp_id, 'aexp_old', aexp_old)
  call hdf5_restore_header_dp_checked(grp_id, 'epot_tot_int', epot_tot_int)
  call hdf5_restore_header_dp_checked(grp_id, 'epot_tot_old', epot_tot_old)
  call hdf5_restore_header_dp_checked(grp_id, 'mass_sph', mass_sph)
  call hdf5_restore_header_string_checked(grp_id, 'ordering', ordering_file)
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
     qh_checkpoint_step=nstep_coarse
     qh_checkpoint_restored=.true.
  endif
  call hdf5_close_group(grp_id)
  if(extend_qumond_level.and.sink)then
     call hdf5_open_group('/sinks', grp_id)
     call hdf5_restore_header_int_checked(grp_id, 'nsink', saved_sinks)
     call hdf5_close_group(grp_id)
     ! The legacy Bondi sampler changes radius with the requested cap.
     ! Coordinate a separate prescription transition for existing sinks.
     if(saved_sinks/=0)then
        if(myid==1)write(*,*) 'ERROR: QUMOND restart extension with existing Bondi sinks is unsupported'
        call hdf5_restart_abort
     endif
  endif

  iout=restart_output_index(cosmo,noutput,aout,tout,aexp,t)
  nstep_coarse_old = nstep_coarse

  if(myid==1) write(*,*) 'Restarting at t=', t, ' nstep_coarse=', nstep_coarse

  !=====================================================
  ! Step 2: Check ncpu_file vs ncpu
  !=====================================================
  call get_environment_variable('RAR_HDF5_PRESERVE_HILBERT', preserve_env, status=hdf5_attr_status)
  preserve_hilbert = qh_checkpoint_restored.or.(hdf5_attr_status == 0 .and. trim(preserve_env) == '1')
  if(preserve_hilbert) then
     if(ncpu_file /= ncpu .or. trim(ordering_file) /= 'hilbert' .or. &
          trim(ordering) /= 'hilbert' .or. bimond_twin_matter) then
        if(myid==1) write(*,*) 'ERROR: saved Hilbert restore requires unchanged rank count and Hilbert ordering'
        call hdf5_restart_abort
     end if
  end if
  if(preserve_hilbert .or. ncpu_file /= ncpu .or. trim(ordering_file) /= trim(ordering)) then
     if(bimond_twin_matter)then
        if(myid==1)write(*,'(A)') 'ERROR: twin BIMOND resta
```
