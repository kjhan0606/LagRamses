! Phase 0 runtime adapter for the RAMSES stellar-particle feedback loop.
!
! The legacy feedback routine interpolates a prompt table and overlaps the
! total-metal field with the first chemical field.  This adapter evaluates an
! age increment through the Phase 0 SSP driver and deposits total metal plus
! eleven independently tracked ejecta fields without that overlap.

module stellar_ramses_runtime
#ifdef STELLAR_RADIOACTIVE
  use stellar_enrichment_config, only: configured_radioactive_model,configured_radioactive_path
  use stellar_radioactive_sources, only: configure_radioactive_source,radioactive_source_identity
  use stellar_radioactive_decay, only: radioactive_model
  use stellar_source_increment, only: age_radioactive_source
#endif
#ifdef SNRT
  use snrt_parsec_source, only: parsec_sed_bind
#endif
#ifdef DUST_DYNAMICS
  use dust_phase_state, only: dust_phase_masses
  use stellar_source_increment, only: source_condensed_donors,source_condensed_momentum
#endif
  use cosmic_ray_physics, only: cr_enabled,cr_source_partition
#if defined(SNRT) && defined(DUST_LIVE)
  use dust_mass_physics, only: dust_mass_enabled,dust_condense,dust_composition_enabled, &
       dust_two_size_enabled,dust_injection_bins,dust_sn_shocks,dust_iron_enabled,dust_fe_condensation,olivine_fraction
  use dust_mass_runtime, only: dust_injection_specific_energy
  use dust_mass_physics, only: dust_pah_enabled,dust_pah_condense,dust_pah_nstate
  use dust_pah_live_model, only: pah_live_prepare,pah_injection,pah_injection_specific_u,pah_injection_binding
#endif
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use omp_lib, only: omp_lock_kind, omp_init_lock, omp_set_lock, omp_unset_lock
  use amr_commons
  use pm_commons
  use hydro_commons
  use stellar_enrichment_config, only: stellar_dp, n_stellar_elements, &
       n_stellar_channels, active_element, enable_wind, enable_agb, &
       enable_snii, enable_snia, enable_pisn, default_imf_id, channel_agb, channel_snii, channel_pisn, &
       population_model_id, yield_source_basis_id, configured_imf_mass_min, &
       configured_imf_mass_max, configured_binary_fraction, &
       configured_channel_mass_min, configured_channel_mass_max, &
       channel_owns_terminal_remnant, &
       production_source_model_supported, high_mass_model, high_mass_history_file, user_source_model_requested, &
       high_mass_max_remnant_adjust_fraction, stellar_fate_policy
  use stellar_enrichment_contract, only: stellar_population_t, &
       stellar_source_t, delayed_cooling_source_mass, untracked_ejecta_mass, &
       generic_metal_ejecta_mass
  use stellar_yield_tables, only: stellar_yield_table_t, &
       set_yield_mass_assignment_mode, yield_mass_assignment_piecewise_constant, &
       yield_table_ok
  use stellar_yield_backend, only: load_yield_backend, backend_ok
  use stellar_yield_audit, only: audit_yield_table, prepare_high_mass_history
  use stellar_enrichment_driver, only: compute_stellar_source_increment, check_agb_wd_causality
  use stellar_population_ledger, only: stellar_population_ledger_t, &
       set_white_dwarf_reservoir, apply_snia_event_budget, &
       population_ledger_ok
  use stellar_snia_population_contract, only: &
       snia_population_realization_t, &
       read_snia_population_realization_namelist, &
       evaluate_snia_interval_events, snia_population_contract_ok, validate_snia_population_binding, &
       snia_accounting_strict_wd, snia_accounting_effective_ssp, &
       snia_event_model_identity,validate_snia_event_source
  use stellar_snia_physical_contract, only: snia_physical_contract_t, &
       snia_event_budget_t, read_snia_physical_contract_namelist, &
       build_snia_event_budget, snia_contract_ok
  use stellar_snia_cell_deposition, only: snia_thermal_coupling_t, &
       read_snia_thermal_coupling_namelist, snia_deposition_ok
  use stellar_snia_runtime_accounting, only: &
       reconstruct_prior_snia_return, close_effective_snia_return, snia_accounting_ok
  use stellar_ramses_field_map, only: stellar_field_map_t, clear_field_map, &
       validate_field_map
  use stellar_ramses_bridge, only: build_stellar_source_unew_delta, &
       build_snia_budget_unew_delta, &
       ramses_bridge_ok
  use stellar_native_units, only: code_time_to_age_gyr, &
       code_interval_to_age_gyr, units_ok, solar_mass_cgs
  use stellar_progress_contract, only: stellar_progress_t, &
       progress_initialize, progress_begin, progress_commit, &
       progress_abort, progress_export, progress_ok
#include "amr_index.h"
  implicit none
  private

#ifdef RAR_POPIII
#if defined(SNRT) || defined(DUST_LIVE) || defined(STELLAR_RADIOACTIVE) || defined(USE_CUDA)
#error RAR_POPIII requires a CPU thermal-only build
#endif
! These primitive constants are both consumed by the source algorithm and
! recorded in the HDF5 source identity. Increment the algorithm version if
! interpolation, channel assignment, dispatch, or accounting semantics change.
#include "rar_popiii_constants.inc"
#include "rar_popiii_data.inc"
#endif
  real(stellar_dp), parameter :: source_tolerance = 1.0d-10
  integer, parameter :: phase0_mass_bins = 64
  integer, parameter :: n_stellar_feedback_locks = 4096

  type(stellar_yield_table_t), save :: yield_table
  logical, save :: initialized = .false.
  logical, save :: sources_initialized = .false.
  integer, save :: initialization_ierr = 0
  logical, save :: lowz_table_floor_enabled = .false.
  logical, save :: lowz_floor_notice_emitted = .false.
  real(stellar_dp), save :: lowz_table_min = 0d0
  character(len=1024), save :: loaded_yield_table_path = ''
  integer, save :: loaded_yield_table_rows = 0
  type(snia_population_realization_t), save :: snia_population
  type(snia_physical_contract_t), save :: snia_physical
  type(snia_thermal_coupling_t), save :: snia_coupling
  logical, save :: snia_runtime_contract_initialized = .false.
  type(stellar_field_map_t), save :: runtime_field_map
  integer(omp_lock_kind), save :: stellar_feedback_locks(1:n_stellar_feedback_locks)
  logical, save :: stellar_feedback_locks_initialized = .false.

  public :: phase0_initialize
  public :: phase0_feedback
  public :: phase0_get_runtime_identity
  public :: phase0_prepare_sources, phase0_source_identity, phase0_check_source_consensus
#ifdef SNRT
  public :: phase0_bind_radiation
#endif

contains

#ifdef RAR_POPIII
#include "rar_popiii.inc"
#endif
  subroutine phase0_initialize(ierr)
    integer, intent(out) :: ierr
    integer :: map_ierr, element
    character(len=256) :: map_message

    if (initialized .or. initialization_ierr /= 0) then
       ierr = initialization_ierr
       return
    end if

    call phase0_prepare_sources(ierr)
    if(ierr/=0)return

    if (.not. metal) then
       ierr = 30
       initialization_ierr = ierr
       if (myid == 1) write(*,*) 'Phase 0 requires metal=.true.'
       return
    end if
    if (imetal < 1 .or. ichem < 1 .or. ichem+n_stellar_elements-1 > nvar) then
       ierr = 31
       initialization_ierr = ierr
       if (myid == 1) write(*,*) 'Phase 0 chemical field map exceeds NVAR'
       return
    end if

    ! The production caller is compiled for three dimensions and the SNIa
    ! increment carries three momentum components.  Do not silently mix a
    ! three-component energy expression with a lower-dimensional write.
    if (ndim /= 3) then
       ierr = 32
       initialization_ierr = ierr
       if (myid == 1) write(*,*) 'Phase 0 requires ndim==3'
       return
    end if

    call clear_field_map(runtime_field_map)
    runtime_field_map%density_index = 1
    runtime_field_map%energy_index = ndim + 2
    runtime_field_map%momentum_index = (/2, 3, 4/)
    runtime_field_map%total_metal_index = imetal
    if (delayed_cooling) then
       runtime_field_map%delayed_cooling_index = idelay
    else
       runtime_field_map%delayed_cooling_index = 0
    end if
    do element = 1, n_stellar_elements
       if (active_element(element)) then
          runtime_field_map%element_index(element) = ichem + element - 1
       else
          runtime_field_map%element_index(element) = 0
       end if
    end do
#ifdef STELLAR_RADIOACTIVE
    if(trim(configured_radioactive_model)/='none')runtime_field_map%radioactive_index=[iradioactive,iradioactive+1]
#endif
    call validate_field_map(runtime_field_map, nvar, ndim, map_ierr, map_message)
    if (map_ierr /= 0) then
       ierr = 33
       initialization_ierr = ierr
       if (myid == 1) write(*,*) 'Phase 0 field map is invalid: ', &
            map_ierr, ' ', trim(map_message)
       return
    end if
    call initialize_stellar_feedback_locks()

    initialized = .true.
    initialization_ierr = 0
    if (myid == 1) then
       write(*,*) 'Phase 0 stellar enrichment enabled'
       write(*,*) '  table rows = ', yield_table%n_rows
       write(*,*) '  total-metal field = ', imetal
       write(*,*) '  first element field = ', ichem
       write(*,*) '  total-energy field = ', runtime_field_map%energy_index
       if (delayed_cooling) write(*,*) '  delayed-cooling field = ', idelay
       write(*,*) '  mass assignment = piecewise source-cell'
    end if
  end subroutine phase0_initialize

#ifdef SNRT
  subroutine phase0_bind_radiation(ierr)
    integer,intent(out)::ierr
    call phase0_prepare_sources(ierr)
    if(ierr/=0)return
    call parsec_sed_bind(yield_table,ierr)
  end subroutine
#endif

  subroutine phase0_prepare_sources(ierr)
    integer,intent(out)::ierr
    logical::lookup_history_allowed
    character(len=1024)::filename
    integer::status,table_ierr,audit_ierr,coverage_ierr,assignment_ierr,lowz_status
    character(len=16)::lowz_env
    logical::exists
    ierr=initialization_ierr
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
               'Phase 0 SNIa runtime contract is invalid: ', status
          return
       end if
    end if
    if (.not. production_source_model_supported() .and. .not. user_source_model_requested()) then
       ierr = 3
       initialization_ierr = ierr
       if (myid == 1) write(*,*) &
            'Phase 0 source model is not implemented for production'
       return
    end if
    call get_environment_variable('PHASE0_YIELD_TABLE', filename, status=status)
    if (status /= 0 .or. len_trim(filename) == 0) then
       ierr = 1
       initialization_ierr = ierr
       if (myid == 1) write(*,*) &
            'Phase 0 requires PHASE0_YIELD_TABLE; embedded fallback is disabled'
       return
    else
       inquire(file=trim(filename), exist=exists)
       if (.not. exists) then
          ierr = 2
          initialization_ierr = ierr
          if (myid == 1) write(*,*) 'Phase 0 yield table not found: ', trim(filename)
          return
       end if
       call load_yield_backend(trim(filename), .false., yield_table, table_ierr)
    end if
    if (table_ierr /= backend_ok) then
       ierr = 10 + table_ierr
       initialization_ierr = ierr
       if (myid == 1) write(*,*) 'Phase 0 yield table load failed: ', table_ierr
       return
    end if
    if (user_source_model_requested()) then
       call prepare_high_mass_history(yield_table, high_mass_history_file, table_ierr)
       if (table_ierr /= 0) then
          ierr=200+table_ierr
          initialization_ierr=ierr
          if(myid==1)write(*,*) 'High-mass history rejected: ',table_ierr
          return
       endif
    endif
#if defined(SNRT) && defined(DUST_LIVE)
    if(dust_composition_enabled())then
       block
         use stellar_yield_tables, only: prepare_dust_yields
         call prepare_dust_yields(yield_table,table_ierr)
       end block
       if(table_ierr/=0)then
          ierr=300+table_ierr;initialization_ierr=ierr
          if(myid==1)write(*,*)'Dust source-segment condensation rejected: ',table_ierr
          return
       endif
    endif
#endif
    ! Production source evaluation must not invent terminal outcomes between
    ! discrete source mass nodes.  The mode affects only mass assignment;
    ! metallicity, age, and any source-node fate axes remain independently
    ! governed by their resolver contracts.
    call set_yield_mass_assignment_mode(yield_table, &
         yield_mass_assignment_piecewise_constant, assignment_ierr)
    if (assignment_ierr /= yield_table_ok) then
       ierr = 11
       initialization_ierr = ierr
       if (myid == 1) write(*,*) &
            'Phase 0 source-cell mass assignment mode is invalid: ', assignment_ierr
       return
    end if
    call audit_yield_table(yield_table, 1.0d-8, audit_ierr, .true., &
         channel_owns_terminal_remnant,(/enable_wind,enable_agb,enable_snii,.false.,enable_pisn/))
    if (audit_ierr /= 0) then
       ierr = 20 + audit_ierr
       initialization_ierr = ierr
       if (myid == 1) write(*,*) 'Phase 0 yield table audit failed: ', audit_ierr
       return
    end if
    call audit_enabled_channel_coverage(yield_table, coverage_ierr)
    if (coverage_ierr /= 0) then
       ierr = 120 + coverage_ierr
       initialization_ierr = ierr
       if (myid == 1) write(*,*) &
            'Phase 0 yield table does not cover enabled channel: ', coverage_ierr
       return
    end if

#ifdef STELLAR_RADIOACTIVE
    if(trim(configured_radioactive_model)/='none')then
       ierr=160
       if(trim(configured_radioactive_model)/=radioactive_model.or..not.all(active_element))return
       call configure_radioactive_source(yield_table,trim(configured_radioactive_path),ierr)
       if(ierr/=0)then
          if(myid==1)write(*,*)'Radioactive companion binding failed: ',ierr
          return
       endif
    endif
#endif
    ! Explicit sensitivity-only extrapolation. Preserve the actual gas and
    ! star metallicities; use the minimum enriched node only for source lookup.
    ! Only the experimental synchronized MPI reader can restore this
    ! diagnostic. The source vector also binds the lookup threshold.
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
       lookup_history_allowed=nrestart==0
#ifdef RAR_POPIII_Q_MPI
       ! Startup runs before the HDF5 header is available. Check the
       ! actual history at HDF5 identity comparison and again at deposit.
       if(nrestart>0)lookup_history_allowed=ncpu>1.and.cosmo.and.use_mond.and.sink.and. &
            rar_composite_birth.and.rar_early_gas_refine.and..not.rar_adaptive_birth.and. &
            pic.and.trim(informat)=='hdf5'.and..not.ic_refmap_fixed
#endif
       if(.not.lookup_history_allowed.or..not.yield_table%high_mass_ready.or..not.allocated(yield_table%hm_z))then
          ierr=192;initialization_ierr=ierr;lowz_table_floor_enabled=.false.
          if(myid==1)write(*,*) 'ERROR: inadmissible low-Z diagnostic history or missing high-mass grid'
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

    sources_initialized=.true.
    loaded_yield_table_path=trim(filename)
    loaded_yield_table_rows=yield_table%n_rows
    if(myid==1.and.yield_table%high_mass_ready)then
       write(*,*) 'HIGH_MASS_HISTORY_READY USER_SELECTED_MODEL ',trim(high_mass_model)
       write(*,*) 'model: ',trim(yield_table%high_mass_identity(1))
       write(*,*) 'wind interpolation: cumulative linear; terminal event: lifetime step'
       write(*,*) 'remnant adjustments [Msun]: ',yield_table%hm_adjustment
       if(yield_table%net_yield_diagnostic_unavailable)then
          if(any(yield_table%net_yield_channel_available))then
             write(*,*) 'Net yield availability [wind,AGB,SNII,SNIa,PISN]: ',yield_table%net_yield_channel_available
             write(*,*) 'Unavailable-channel net columns are placeholders; gross ejecta drive feedback'
          else
             write(*,*) 'Net yields unavailable: zero diagnostic placeholders; gross ejecta drive feedback'
          endif
       endif
       if(allocated(yield_table%agb_terminal_row))then
          if(any(yield_table%agb_terminal_jump_fraction/=1d0))then
             write(*,*) 'AGB source wind histories; residual envelope and remnant at terminal age'
          else
             write(*,*) 'AGB terminal release: envelope and WD together; nearest source-mass fractions'
          endif
       endif
    endif
  end subroutine phase0_prepare_sources

  subroutine phase0_source_identity(values,ierr,reading_checkpoint)
#ifdef RAR_POPIII_Q_MPI
    use poisson_commons, only: qh_checkpoint_restored,qh_checkpoint_sources,qh_cloud_recorded, &
         qh_checkpoint_previous,qh_checkpoint_generation,qh_checkpoint_step
#endif
    logical,optional,intent(in)::reading_checkpoint
    real(stellar_dp),allocatable,intent(out)::values(:)
    integer,intent(out)::ierr
    real(stellar_dp)::labels(7*128)
    real(stellar_dp),allocatable::snia_values(:)
#ifdef STELLAR_RADIOACTIVE
    real(stellar_dp),allocatable::radioactive_values(:)
#endif
    character(len=128)::names(7)
    integer::i,j,k
    call phase0_prepare_sources(ierr)
    if(ierr/=0)return
#ifdef RAR_POPIII_Q_MPI
    if(present(reading_checkpoint).and.lowz_table_floor_enabled)then
       if(reading_checkpoint)then
          if(.not.(nrestart>0.and.qh_checkpoint_restored.and.qh_cloud_recorded.and. &
               qh_checkpoint_sources==127.and.qh_checkpoint_step>0.and. &
               qh_checkpoint_previous==qh_checkpoint_step-1.and. &
               qh_checkpoint_generation==qh_checkpoint_step))then
             ierr=192
             return
          endif
       endif
    endif
#endif
    if(.not.yield_table%high_mass_ready)then
       ierr=6
       return
    endif
    names(:4)=yield_table%high_mass_identity
    names(5)=high_mass_model;names(6)=stellar_fate_policy;names(7)='wind_linear_terminal_step_mass_fraction_v1'
    k=0
    do i=1,7
       do j=1,128
          k=k+1;labels(k)=iachar(names(i)(j:j))
       enddo
    enddo
    ! Checkpoint the actual consumed values, not a path or user-supplied hash.
    values=[1d0,real(yield_table%n_rows,stellar_dp),real(size(yield_table%hm_mass),stellar_dp), &
         real(default_imf_id,stellar_dp),real(population_model_id,stellar_dp),configured_binary_fraction, &
         configured_imf_mass_min,configured_imf_mass_max,high_mass_max_remnant_adjust_fraction, &
         merge(1d0,0d0,enable_wind),merge(1d0,0d0,enable_agb),merge(1d0,0d0,enable_snii), &
         merge(1d0,0d0,enable_snia),merge(1d0,0d0,enable_pisn),merge(1d0,0d0,active_element), &
         configured_channel_mass_min,configured_channel_mass_max,labels, &
         real(yield_table%channel,stellar_dp),yield_table%initial_mass,yield_table%birth_metallicity, &
         yield_table%age_gyr,yield_table%returned_mass,yield_table%remnant_mass,yield_table%energy, &
         reshape(yield_table%momentum,[yield_table%n_rows*3]), &
         reshape(yield_table%ejected_mass,[yield_table%n_rows*n_stellar_elements]), &
         reshape(yield_table%net_yield,[yield_table%n_rows*n_stellar_elements]), &
         yield_table%hm_mass,yield_table%hm_z,yield_table%hm_age,yield_table%hm_remnant,yield_table%hm_adjustment]
    ! Keep existing exact-Z, SNIa-off checkpoints readable. Extensions bind
    ! the new Z policy and EVERY consumed SNIa contract value, not just labels.
    if(lowz_table_floor_enabled)values=[values,13d0,1d0,lowz_table_min]
    if(yield_table%high_mass_linear_z)values=[values,2d0,1d0]
    if(yield_table%high_mass_version==4)values=[values,10d0,4d0,real(yield_table%hm_fate,stellar_dp)]
    if(yield_table%high_mass_version==5)values=[values,11d0,5d0, &
         real(yield_table%hm_fate,stellar_dp),real(yield_table%hm_terminal_channel,stellar_dp), &
         real(yield_table%hm_remnant_kind,stellar_dp),yield_table%hm_radiation_stop]
    if(yield_table%net_yield_diagnostic_unavailable)values=[values,5d0,1d0]
    if(any(yield_table%net_yield_channel_available).and..not.all(yield_table%net_yield_channel_available)) &
         values=[values,8d0,merge(1d0,0d0,yield_table%net_yield_channel_available)]
    if(allocated(yield_table%agb_terminal_row))values=[values,6d0,1d0]
    if(allocated(yield_table%agb_terminal_jump_fraction))then
       if(any(yield_table%agb_terminal_jump_fraction/=1d0)) &
            values=[values,9d0,yield_table%agb_terminal_jump_fraction]
    endif
    if(allocated(yield_table%agb_remnant_kind))then
       if(any(yield_table%agb_remnant_kind/=0))values=[values,7d0,real(size(yield_table%agb_remnant_kind),stellar_dp), &
            real(yield_table%agb_remnant_kind,stellar_dp)]
    endif
    if(enable_agb.or.(enable_wind.and.configured_channel_mass_min(1)<40d0).or. &
         (enable_snii.and.configured_channel_mass_min(3)<40d0))values=[values,4d0,1d0]
    if(enable_snia)then
       call phase0_snia_identity(snia_values)
       values=[values,3d0,snia_values]
    endif
#ifdef STELLAR_RADIOACTIVE
    if(trim(configured_radioactive_model)/='none')then
       call radioactive_source_identity(radioactive_values)
       values=[values,12d0,real(iradioactive,stellar_dp),real(iradioactive+1,stellar_dp),radioactive_values]
    endif
#endif
#ifdef RAR_POPIII
    ! Identity version 2: exact-Z dispatch, log lifetime interpolation, linear
    ! yields and terminal-only SNII.  Reshape records the table column-major.
    ! The RAR_POPIII_V1 ledger marker is a separate log-format version.
    values=[values,14d0,2d0,real(size(p3_mass),stellar_dp),real(size(p3_life_mass),stellar_dp), &
         real(size(p3_life_myr),stellar_dp),real(size(p3_grid,1),stellar_dp), &
         real(size(p3_grid,2),stellar_dp),real(channel_snii,stellar_dp),real(p3_tracked_elements,stellar_dp), &
         p3_imf_lo,p3_imf_hi,p3_number_exponent,p3_mass_exponent,p3_midpoint_exponent,p3_event_energy, &
         p3_dispatch_metallicity,p3_gyr_to_myr,p3_narrow_limit,p3_ledger_tolerance, &
         p3_mass,p3_life_mass,p3_life_myr,reshape(p3_grid,[size(p3_grid)])]
#ifdef RAR_POPIII_Q_MPI
    ! Pin experimental restart admission separately from the yield table.
    values=[values,15d0,1d0]
#elif defined(RAR_POPIII_L_MPI)
    ! During restore the saved identity describes the writer. Validate it
    ! against the file header. New outputs and consensus use the live count.
    block
    integer :: writer_ranks
    writer_ranks=ncpu
    if(present(reading_checkpoint))then
       if(reading_checkpoint)writer_ranks=ncpu_file
    endif
    values=[values,16d0,1d0,real(writer_ranks,stellar_dp),real(levelmin,stellar_dp),real(nlevelmax,stellar_dp), &
         merge(1d0,0d0,rar_adaptive_birth),real(ivar_refine,stellar_dp),real(rar_birth_level,stellar_dp), &
         rar_birth_cut,var_cut_refine,mass_cut_refine,merge(1d0,0d0,sink_AGN),eAGN_T,eAGN_K, &
         merge(1d0,0d0,use_mond),merge(1d0,0d0,sink),merge(1d0,0d0,cosmo), &
         merge(1d0,0d0,pic),merge(1d0,0d0,hydro),merge(1d0,0d0,poisson)]
    end block
#endif
#endif
  end subroutine phase0_source_identity

  subroutine phase0_snia_identity(values)
    real(stellar_dp),allocatable,intent(out)::values(:)
    real(stellar_dp),allocatable::event_values(:)
    character(len=128)::names(11)
    real(stellar_dp)::labels(11*128)
    character(len=128)::accounting_names(2)
    real(stellar_dp)::accounting_labels(256)
    integer::i,j,k
    names=[snia_population%population_source_id,snia_population%metallicity_factor_source_id, &
         snia_population%source_commit_binding,snia_population%approval_id, &
         snia_physical%yield_source_id,snia_physical%yield_source_sha256, &
         snia_physical%source_commit_binding,snia_physical%conversion_code_sha256,snia_physical%approval_id, &
         snia_coupling%source_commit_binding,snia_coupling%approval_id]
    k=0
    do i=1,11
       do j=1,128
          k=k+1;labels(k)=iachar(names(i)(j:j))
       enddo
    enddo
    values=[labels,merge(1d0,0d0,snia_population%approved), &
         real(snia_population%population_model_id,stellar_dp),real(snia_population%imf_id,stellar_dp), &
         snia_population%binary_fraction,snia_population%imf_conversion_factor, &
         snia_population%minimum_delay_gyr,snia_population%maximum_delay_gyr, &
         snia_population%power_law_index,snia_population%events_per_initial_msun, &
         real(snia_population%event_realization_policy,stellar_dp), &
         real(snia_population%binary_fraction_policy,stellar_dp),real(snia_population%metallicity_policy,stellar_dp), &
         merge(1d0,0d0,snia_physical%approved),real(snia_physical%wd_debit_policy,stellar_dp), &
         real(snia_physical%shortfall_policy,stellar_dp),real(snia_physical%momentum_policy,stellar_dp), &
         snia_physical%returned_mass_per_event,snia_physical%terminal_remnant_per_event, &
         snia_physical%wd_debit_per_event,snia_physical%energy_per_event,snia_physical%momentum_per_event, &
         snia_physical%radial_momentum_per_event,snia_physical%ejected_mass_per_event,snia_physical%net_yield_per_event, &
         merge(1d0,0d0,snia_coupling%approved),real(snia_coupling%mode,stellar_dp), &
         snia_coupling%thermal_fraction,merge(1d0,0d0,snia_coupling%include_event_momentum_kinetic)]
    ! Preserve historical strict-WD checkpoints; the new mode adds an explicit
    ! versioned identity, so switching modes on restart is rejected both ways.
    if (snia_population%mass_accounting == snia_accounting_effective_ssp) then
       accounting_names(1)=snia_population%mass_accounting
       accounting_names(2)=snia_population%accounting_approval_id
       k=0
       do i=1,2
          do j=1,128
             k=k+1;accounting_labels(k)=iachar(accounting_names(i)(j:j))
          enddo
       enddo
       values=[values,7d0,accounting_labels]
    endif
    call snia_event_model_identity(snia_population,event_values)
    if(size(event_values)>0)values=[values,event_values]
  end subroutine phase0_snia_identity

  subroutine phase0_check_source_consensus(ierr)
    integer,intent(out)::ierr
    real(stellar_dp),allocatable::values(:),reference(:)
    integer::status,info,n,nroot,local_error
    include 'mpif.h'
    call phase0_source_identity(values,status)
    call MPI_Allreduce(status,ierr,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(ierr/=0.or.info/=0)then
       ierr=max(1,ierr)
       return
    endif
    n=size(values);nroot=n
    call MPI_Bcast(nroot,1,MPI_INTEGER,0,MPI_COMM_WORLD,info)
    local_error=merge(0,1,n==nroot.and.info==0)
    call MPI_Allreduce(local_error,ierr,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(ierr/=0)return
    allocate(reference(n));reference=values
    call MPI_Bcast(reference,n,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,info)
    local_error=merge(0,1,all(reference==values).and.info==0)
    call MPI_Allreduce(local_error,ierr,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  end subroutine phase0_check_source_consensus

  subroutine initialize_stellar_feedback_locks()
    integer :: lock_index

    ! This is called before thermal_feedback enters its OpenMP region.  A
    ! striped lock array avoids the lost-update window of one atomic operation
    ! per conserved field while allowing unrelated cells to proceed together.
    if (stellar_feedback_locks_initialized) return
    do lock_index = 1, n_stellar_feedback_locks
       call omp_init_lock(stellar_feedback_locks(lock_index))
    end do
    stellar_feedback_locks_initialized = .true.
  end subroutine initialize_stellar_feedback_locks

  subroutine load_snia_runtime_contract(ierr)
    ! The runtime handoff is one ordered, auditable file.  All three groups
    ! must be present, validated, and bound to the same immutable source
    ! commit and named approval.  No defaults or JSON-sidecar inference are
    ! permitted here.
    integer, intent(out) :: ierr
    character(len=1024) :: filename
    integer :: status, unit, open_ierr, read_ierr
    logical :: exists

    ierr = 0
    call get_environment_variable('PHASE0_SNIA_RUNTIME_CONTRACT', filename, &
         status=status)
    if (status /= 0 .or. len_trim(filename) == 0) then
       ierr = 1
       return
    end if
    inquire(file=trim(filename), exist=exists)
    if (.not. exists) then
       ierr = 2
       return
    end if
    open(newunit=unit, file=trim(filename), status='old', action='read', &
         iostat=open_ierr)
    if (open_ierr /= 0) then
       ierr = 3
       return
    end if

    call read_snia_population_realization_namelist(unit, snia_population, read_ierr)
    if (read_ierr /= snia_population_contract_ok) then
       close(unit)
       ierr = 10 + read_ierr
       return
    end if
    call read_snia_physical_contract_namelist(unit, snia_physical, read_ierr)
    if (read_ierr /= snia_contract_ok) then
       close(unit)
       ierr = 20 + read_ierr
       return
    end if
    call read_snia_thermal_coupling_namelist(unit, snia_coupling, read_ierr)
    close(unit)
    if (read_ierr /= snia_deposition_ok) then
       ierr = 30 + read_ierr
       return
    end if
    if (trim(snia_population%source_commit_binding) /= &
         trim(snia_physical%source_commit_binding) .or. &
         trim(snia_population%source_commit_binding) /= &
         trim(snia_coupling%source_commit_binding) .or. &
         trim(snia_population%approval_id) /= trim(snia_physical%approval_id) .or. &
         trim(snia_population%approval_id) /= trim(snia_coupling%approval_id)) then
       ierr = 40
       return
    end if
    call validate_snia_population_binding(snia_population, default_imf_id, &
         population_model_id, configured_binary_fraction, read_ierr)
    if (read_ierr /= snia_population_contract_ok) then
       ierr = 41
       if (myid == 1) then
          write(*,'(A,2I4)') ' SNIa IMF mismatch check: runtime / contract=', &
               default_imf_id, snia_population%imf_id
          write(*,'(A,2I4)') ' SNIa population check: runtime / contract=', &
               population_model_id, snia_population%population_model_id
          write(*,'(A,2ES16.7)') ' SNIa binary fraction check: runtime / contract=', &
               configured_binary_fraction, snia_population%binary_fraction
       end if
       return
    end if
    if(trim(snia_population%metallicity_factor_source_id)/='snia_metallicity_factor_constant_unity_v1')then
       ierr=42 ! The live DTD call supplies unity, not an unimplemented Z model.
       return
    endif
    call validate_snia_event_source(snia_population,snia_physical%returned_mass_per_event, &
         snia_physical%wd_debit_per_event,snia_physical%terminal_remnant_per_event, &
         snia_physical%yield_source_id,snia_physical%yield_source_sha256,read_ierr)
    if(read_ierr/=snia_population_contract_ok)then
       ierr=43
       return
    endif
    snia_runtime_contract_initialized = .true.
    if (myid == 1) then
       write(*,'(a,a)') 'SNIa mass accounting: ', trim(snia_population%mass_accounting)
       if (snia_population%mass_accounting == snia_accounting_effective_ssp) then
          write(*,'(a,a)') 'SNIa accounting approval: ', trim(snia_population%accounting_approval_id)
          write(*,'(a)') 'Effective SSP: aggregate stellar-mass debit; NOT a resolved WD/binary population'
       endif
    endif
  end subroutine load_snia_runtime_contract

  subroutine phase0_get_runtime_identity(path, n_rows, is_loaded)
    character(len=*), intent(out) :: path
    integer, intent(out) :: n_rows
    logical, intent(out) :: is_loaded

    path = loaded_yield_table_path
    n_rows = loaded_yield_table_rows
    is_loaded = initialized
  end subroutine phase0_get_runtime_identity

  subroutine audit_enabled_channel_coverage(table, ierr)
    type(stellar_yield_table_t), intent(in) :: table
    integer, intent(out) :: ierr
    logical :: enabled(n_stellar_channels), found
    real(stellar_dp) :: table_min, table_max, scale
    integer :: channel, row

    enabled = (/enable_wind, enable_agb, enable_snii, enable_snia, enable_pisn/)
    ! SNIa has its own per-event physical input and DTD; no fake canonical
    ! per-star SNIa rows are required or consumed by the generic SSP driver.
    enabled(4)=.false.
    ierr = 0
    do channel = 1, n_stellar_channels
       if (.not. enabled(channel)) cycle
       found = .false.
       table_min = huge(1.0_stellar_dp)
       table_max = -huge(1.0_stellar_dp)
       do row = 1, table%n_rows
          if (table%channel(row) /= channel) cycle
          found = .true.
          table_min = min(table_min, table%initial_mass(row))
          table_max = max(table_max, table%initial_mass(row))
       end do
       scale = max(1.0_stellar_dp, abs(configured_channel_mass_min(channel)), &
            abs(configured_channel_mass_max(channel)))
       if (.not. found .or. &
            table_min > configured_channel_mass_min(channel) + &
                 source_tolerance * scale .or. &
            table_max < configured_channel_mass_max(channel) - &
                 source_tolerance * scale) then
          ierr = channel
          return
       end if
    end do
  end subroutine audit_enabled_channel_coverage

  subroutine phase0_feedback(ilevel, kgrid, subnump, ierr)
    integer, intent(in) :: ilevel, kgrid, subnump
    integer, intent(out) :: ierr
    integer :: jgrid, npart1, jpart, ipart, next_part, igrid
    integer :: local_ierr

    ierr = 0
    if (.not. initialized) call phase0_initialize(ierr)
    if (ierr /= 0 .or. subnump <= 0 .or. kgrid <= 0) return

    igrid = kgrid
    do jgrid = 1, subnump
       npart1 = numbp(igrid)
       if (npart1 > 0) then
          ipart = headp(igrid)
          do jpart = 1, npart1
             next_part = nextp(ipart)
             if (ptypep(ipart) == PTYPE_STAR) then
                call deposit_one_star(ilevel, igrid, ipart, local_ierr)
                if (local_ierr /= 0) then
                   ierr = local_ierr
                   return
                end if
             end if
             ipart = next_part
          end do
       end if
       igrid = next(igrid)
    end do
  end subroutine phase0_feedback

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
         qumond_checkpoint_source_mode()==127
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
#ifdef RAR_POPIII
    logical :: primordial_allowed
#endif
#if defined(RAR_POPIII_Q_MPI) || defined(RAR_POPIII_L_MPI)
    real(stellar_dp) :: previous_code
    integer :: receiver_grid,receiver_owner
    integer :: audit_from
#endif
    type(stellar_progress_t) :: progress
    type(snia_event_budget_t) :: snia_budget

    ierr = 0
    age_code = texp - tpp(ipart)
#if defined(RAR_POPIII_Q_MPI) || defined(RAR_POPIII_L_MPI)
    previous_code=indtab(ipart)
#endif
#ifdef RAR_POPIII_Q_MPI
    if(nrestart/=0.and.lowz_table_floor_enabled)then
       if(.not.primordial_mpi_endpoint())then
          ierr=192
          return
       endif
    endif
#endif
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
    if(population%birth_metallicity==p3_dispatch_metallicity)then
       apply_ia=.false.
       source_ierr=5
       primordial_allowed=nrestart==0.and. &
            (rar_adaptive_birth.or.(qh_evolve.and.qh_stellar_pic.and.qh_stellar_sources.and. &
             (ic_refmap_fixed.neqv.qh_regrid).and.(sink.eqv.qh_sink_sources).and.ncpu==1))
#ifdef RAR_POPIII_Q_MPI
       if(.not.primordial_allowed)primordial_allowed=primordial_mpi_endpoint()
#elif defined(RAR_POPIII_L_MPI)
       if(nrestart>0)primordial_allowed=rar_lmpi_header_ok.and.rar_lmpi_source_ok.and. &
            rar_adaptive_birth.and..not.ic_refmap_fixed.and..not.qh_evolve.and..not.use_mond.and. &
            ncpu>1.and..not.lowz_table_floor_enabled.and.trim(informat)=='hdf5'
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
       call progress_abort(progress, progress_ierr)
       return
    end if

    ! Build the complete generic source row in scratch. Keep wind/AGB/SNII
    ! channel kinetic energies separate, and independent of SNIa below;
    ! cancellation of net momentum must not discard component energy.
    call build_stellar_source_unew_delta(source, vp(ipart,1:3), scale_mass, &
         scale_momentum, scale_energy, volume, nvar, ndim, runtime_field_map, &
         generic_delta, source_tolerance, snia_bridge_ierr, channel_resolved=.true.)
    if (snia_bridge_ierr /= ramses_bridge_ok) then
       ierr = 86
       if (myid == 1) write(*,*) 'Phase 0 generic source staging failed: ', &
            snia_bridge_ierr
       call progress_abort(progress, progress_ierr)
       return
    end if

    snia_delta = 0.0d0
    if (apply_ia) then
       do element = 1, n_stellar_elements
          snia_element_var(element) = runtime_field_map%element_index(element)
       end do
       call build_snia_budget_unew_delta(snia_budget, snia_coupling, &
            vp(ipart,1:3) * scale_v, scale_l, scale_d, scale_v, nvar, volume, &
            runtime_field_map%density_index, runtime_field_map%energy_index, &
            runtime_field_map%momentum_index, snia_delta, source_tolerance, &
            snia_bridge_ierr, runtime_field_map%total_metal_index, snia_element_var)
       if (snia_bridge_ierr /= ramses_bridge_ok) then
          ierr = 82
          if (myid == 1) write(*,*) 'Phase 0 SNIa source staging failed: ', &
               snia_bridge_ierr
          call progress_abort(progress, progress_ierr)
          return
       end if
    end if
    if (.not. all(ieee_is_finite(snia_delta))) then
       ierr = 87
       call progress_abort(progress, progress_ierr)
       return
    end if

    staged_delta = generic_delta + snia_delta
    cr_energy=0;cr_snia_energy=0
    if(apply_ia)cr_snia_energy=snia_budget%energy*snia_coupling%thermal_fraction
    if(cr_enabled)then
       call cr_source_partition(source%channel_energy(channel_snii)+source%channel_energy(channel_pisn), &
            cr_snia_energy,cr_energy,snia_bridge_ierr)
       if(snia_bridge_ierr/=0)then
          ierr=91
          call progress_abort(progress,progress_ierr)
          return
       endif
       ! Set an already included total-energy component, not an extra source.
       ! This row follows the SAME lock, MPI reverse exchange and progress commit.
       staged_delta(inener)=cr_energy/scale_energy/volume
    endif
#if defined(SNRT) && defined(DUST_LIVE)
    if(dust_mass_enabled)then
       dust_fe_source=0
       pah_source=0
       if(dust_composition_enabled())then
          dust_source=sum(source%dust_species);snia_bridge_ierr=0
          if(any(source%dust_species<0).or..not.all(ieee_is_finite(source%dust_species)))snia_bridge_ierr=1
          staged_delta(idust_species:idust_species+1)=source%dust_species/scale_mass/volume
          if(dust_two_size_enabled())staged_delta(idust_bins:idust_bins+3)= &
               dust_injection_bins(source%dust_species)/scale_mass/volume
          if(dust_sn_shocks)then
             dust_sn_energy=source%channel_energy(channel_snii)+source%channel_energy(channel_pisn)+ &
                  cr_snia_energy-cr_energy
             if(.not.ieee_is_finite(dust_sn_energy).or.dust_sn_energy<0)then
                ierr=94;call progress_abort(progress,progress_ierr);return
             endif
             ! Transient rows use the SAME cell lock, reverse MPI and progress
             ! commit as all physical sources. No per-particle nonlinear loss.
             staged_delta(idust_shock)=dust_sn_energy/scale_energy/volume
             staged_delta(idust_fresh:idust_fresh+1)=staged_delta(idust_species:idust_species+1)
          endif
       else
          call dust_condense(source%channel_returned_mass(1:3),source%channel_ejected_mass(1:3,1), &
               source%channel_ejected_mass(1:3,2),dust_source,snia_bridge_ierr)
       endif
       if(dust_iron_enabled().and.snia_bridge_ierr==0)then
          ! Explicit comparison fraction of non-Ia Fe AFTER olivine. The
          ! separately coupled SNIa reservoir is not condensed by this model.
          available_fe=sum(source%channel_ejected_mass(1:3,11))-olivine_fraction(11)*source%dust_species(2)
          if(available_fe < -128*epsilon(1d0)*max(source%ejected_mass(11),tiny(1d0)))then
             snia_bridge_ierr=1
          else
             dust_fe_source=dust_fe_condensation*max(0d0,available_fe)
             staged_delta(idust_iron)=0
             staged_delta(idust_iron+1)=dust_fe_source/scale_mass/volume
             dust_source=dust_source+dust_fe_source
          endif
       endif
       if(snia_bridge_ierr==0)call dust_injection_specific_energy( &
            dust_specific_u,snia_bridge_ierr,source%dust_species,dust_fe_source)
       if(snia_bridge_ierr/=0)then
          ierr=92;call progress_abort(progress,progress_ierr);return
       endif
       dust_source_u=dust_source*solar_mass_cgs*dust_specific_u
       if(.not.ieee_is_finite(dust_source_u).or.dust_source_u>source%energy+cr_snia_energy-cr_energy)then
          ierr=93;call progress_abort(progress,progress_ierr);return
       endif
       ! Dust is part of the returned metal mass already in rho/imetal/elements.
       ! Its thermal energy is outside gas total energy: partition, never add twice.
       staged_delta(idust)=dust_source/scale_mass/volume
       staged_delta(idust_energy)=dust_source_u/scale_energy/volume
       staged_delta(ndim+2)=staged_delta(ndim+2)-staged_delta(idust_energy)
       if(dust_pah_enabled())then
          call pah_live_prepare(snia_bridge_ierr)
          if(snia_bridge_ierr/=0)then
             ierr=92;call progress_abort(progress,progress_ierr);return
          endif
          ! Explicit fraction of non-Ia carbon remaining AFTER graphite.
          ! Hydrogen is taken from this same ejecta, never from metallicity.
          call dust_pah_condense(sum(source%channel_ejected_mass(1:3,1)), &
               sum(source%channel_ejected_mass(1:3,3)),source%dust_species(1), &
               pah_source,snia_bridge_ierr)
          if(snia_bridge_ierr/=0)then
             ierr=92;call progress_abort(progress,progress_ierr);return
          endif
          pah_source_u=pah_source*solar_mass_cgs*pah_injection_specific_u
          pah_source_binding=pah_source*solar_mass_cgs*pah_injection_binding()
          if(.not.all(ieee_is_finite([pah_source,pah_source_u,pah_source_binding])).or. &
               dust_source_u+pah_source_u-pah_source_binding>source%energy+cr_snia_energy-cr_energy)then
             ierr=93;call progress_abort(progress,progress_ierr);return
          endif
          staged_delta(idust_pah:idust_pah+dust_pah_nstate()-1)=pah_source/scale_mass/volume*pah_injection
          staged_delta(ndim+2)=staged_delta(ndim+2)-pah_source_u/scale_energy/volume
          ! Named atomization comparison: actual condensation from atomic
          ! gross ejecta releases -Ebinding locally. The resulting negative
          ! PAH binding is derived from the injected number, not extra energy
          ! or a new passive. Zero for all previously supported selectors.
          if(pah_source_binding/=0)staged_delta(ndim+2)=staged_delta(ndim+2)+ &
               pah_source_binding/scale_energy/volume
       endif
       if(dust_relative_motion)then
#ifdef DUST_DYNAMICS
          call dust_phase_masses(staged_delta,injected_phase,snia_bridge_ierr)
          if(snia_bridge_ierr/=0)then
             ierr=95;call progress_abort(progress,progress_ierr);return
          endif
          if(any(injected_phase>0))then
             call source_condensed_donors(source,dust_fe_source,pah_source,snia_bridge_ierr)
             if(snia_bridge_ierr==0)call source_condensed_momentum(source,vp(ipart,1:3),scale_mass, &
                  scale_momentum,volume,dust_iron_enabled(),dust_pah_enabled(),injected_phase, &
                  injected_momentum,snia_bridge_ierr)
             if(snia_bridge_ierr/=0)then
                write(*,*)'ERROR: stellar condensed-mass donor ledger does not close'
                ierr=95;call progress_abort(progress,progress_ierr);return
             endif
             do phase_bin=1,ndust_phase
                phase_index=idust_momentum+3*(phase_bin-1)
                staged_delta(phase_index:phase_index+2)=injected_momentum(:,phase_bin)
             enddo
             ! Generic total p/E already include all ejecta and channel KE.
             ! Appending the grain share changes their partition, not totals.
          endif
#else
          ierr=95;call progress_abort(progress,progress_ierr);return
#endif
       endif
    endif
#endif
    if (.not. all(ieee_is_finite(staged_delta))) then
       ierr = 88
       call progress_abort(progress, progress_ierr)
       return
    end if
    mp_after = particle_mass_before_code - returned_code - snia_returned_code
    if (.not. ieee_is_finite(mp_after) .or. &
         mp_after < -source_tolerance * ledger_scale) then
       ierr = 89
       call progress_abort(progress, progress_ierr)
       return
    end if
    mp_after = max(0.0d0, mp_after)

    ! All fallible validation is complete before this lock.  The row is
    ! re-read under the striped lock because another OpenMP particle may target
    ! the same cell.  Virtual/reception rows are valid here; their partial
    ! values are reconciled later by RAMSES's reverse virtual-cell exchange.
    lock_index = 1 + mod(target_cell - 1, n_stellar_feedback_locks)
    call omp_set_lock(stellar_feedback_locks(lock_index))
    current_row = unew(target_cell,1:nvar)
    proposed_row = current_row + staged_delta
    if (.not. all(ieee_is_finite(current_row)) .or. &
         .not. all(ieee_is_finite(proposed_row))) then
       call omp_unset_lock(stellar_feedback_locks(lock_index))
       ierr = 90
       call progress_abort(progress, progress_ierr)
       return
    end if

    ! Commit the local progress candidate before the first shared write.  The
    ! scalar exported here is only a prepared value; indtab is written below
    ! as part of the same in-process commit and no fallible call follows it.
    call progress_commit(progress, progress_ierr)
    if (progress_ierr /= progress_ok) then
       call omp_unset_lock(stellar_feedback_locks(lock_index))
       ierr = 70
       call progress_abort(progress, progress_ierr)
       return
    end if
    call progress_export(progress, next_indtab, progress_ierr)
    if (progress_ierr /= progress_ok .or. .not. ieee_is_finite(next_indtab)) then
       call omp_unset_lock(stellar_feedback_locks(lock_index))
       ierr = 71
       call progress_abort(progress, progress_ierr)
       return
    end if

    ! One complete in-process commit.  Do not insert calls or error branches
    ! after the first assignment: process-crash and cross-rank atomicity are
    ! explicit deferred limitations of this bundle.
    unew(target_cell,1:nvar) = proposed_row
    mp(ipart) = mp_after
    indtab(ipart) = next_indtab
    call omp_unset_lock(stellar_feedback_locks(lock_index))

    ! Diagnostic of this accepted transaction only. Local row copies retain
    ! the measured difference even if another thread subsequently updates it.
    ! Reception/virtual contributions still require the normal reverse exchange;
    ! these records must not be counted again as separate owner-cell sources.
    accounting_switch = ''
    call get_environment_variable('RAR_STELLAR_COMMIT_LEDGER', accounting_switch, status=accounting_status)
    if (accounting_status == 0 .and. trim(accounting_switch) == '1') then
!$omp critical(rar_stellar_commit_output)
#if defined(RAR_POPIII_Q_MPI) || defined(RAR_POPIII_L_MPI)
       receiver_grid=IGRID_OF(target_cell)
       receiver_owner=cpu_map(father(receiver_grid))
       call get_environment_variable('RAR_RETURN_AUDIT_FROM',accounting_switch,status=accounting_status)
       if(accounting_status==0.and.len_trim(accounting_switch)>0)then
          read(accounting_switch,*,iostat=accounting_status)audit_from
          if(accounting_status==0)then
             if(nstep_coarse>=audit_from.and.any(staged_delta/=0d0))then
                ! Exact binary64 operands, including the state under the lock.
                write(*,'(A,4(1X,I0),*(1X,Z16.16))') 'RAR_RETURN_ROW_V1',myid,idp(ipart),nstep_coarse,target_cell, &
                     transfer([volume,scale_mass,current_row,staged_delta,proposed_row],[0_i8b])
                if(zp(ipart)>0d0)write(*,'(A,3(1X,I0),*(1X,Z16.16))') 'RAR_RETURN_SSP_V1',myid,idp(ipart), &
                     nstep_coarse,transfer([previous_age_gyr,age_gyr,population%initial_mass,source%returned_mass, &
                     source%ejected_mass,metal_ejecta_msun,snia_returned_code],[0_i8b])
             endif
          endif
       endif
       if(lowz_table_floor_enabled)then
          write(*,'(A,1X,8(I0,1X),4(Z16.16,1X))') 'RAR_MPI_SSP_ID_V1',myid,ilevel,ipart,target_cell, &
               idp(ipart),nstep_coarse,receiver_owner,nstep,transfer(previous_code,0_i8b),transfer(next_indtab,0_i8b), &
               transfer(zp(ipart),0_i8b),transfer(population%birth_metallicity,0_i8b)
       endif
       if(population%birth_metallicity==p3_dispatch_metallicity)then
          write(*,'(A,1X,8(I0,1X),2(Z16.16,1X))') 'RAR_POPIII_ID_V1',myid,ilevel,ipart,target_cell, &
               idp(ipart),nstep_coarse,receiver_owner,nstep,transfer(previous_code,0_i8b),transfer(next_indtab,0_i8b)
       endif
#endif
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
  end subroutine deposit_one_star

  subroutine locate_star_cell(ilevel, parent_grid, ipart, target_cell, volume, located)
    integer, intent(in) :: ilevel, parent_grid, ipart
    integer, intent(out) :: target_cell
    real(stellar_dp), intent(out) :: volume
    logical, intent(out) :: located
    integer :: idim, nx_loc, grid_son, cell_number
    integer :: id(3), parent_id(3), cell_id(3)
    integer :: father_cell(1:nvector), kg(1:nvector)
    integer :: nbors_father_cells(1:nvector,1:threetondim)
    integer :: nbors_father_grids(1:nvector,1:twotondim)
    real(stellar_dp) :: dx, scale, dx_loc
    real(stellar_dp) :: x0(3), xpart(3), coordinate(3), skip_loc(3)

    located = .false.
    target_cell = 0
    volume = 0.0d0
    dx = 0.5d0**ilevel
    nx_loc = icoarse_max - icoarse_min + 1
    scale = boxlen / dble(nx_loc)
    dx_loc = dx * scale
    volume = dx_loc**ndim
    skip_loc = 0.0d0
    if (ndim > 0) skip_loc(1) = dble(icoarse_min)
    if (ndim > 1) skip_loc(2) = dble(jcoarse_min)
    if (ndim > 2) skip_loc(3) = dble(kcoarse_min)

    x0 = 0.0d0
    xpart = 0.0d0
    coordinate = 0.0d0
    do idim = 1, ndim
       x0(idim) = xg(parent_grid,idim) - 3.0d0*dx
       xpart(idim) = xp(ipart,idim) / scale + skip_loc(idim)
       coordinate(idim) = (xpart(idim) - x0(idim)) / dx
       id(idim) = int(coordinate(idim))
       parent_id(idim) = id(idim) / 2
       cell_id(idim) = id(idim) - 2*parent_id(idim)
    end do
    if (ndim < 3) then
       id(3) = 0
       parent_id(3) = 0
       cell_id(3) = 0
    end if
    kg(1) = 1 + parent_id(1) + 3*parent_id(2) + 9*parent_id(3)
    father_cell(1) = father(parent_grid)
    call get3cubefather(father_cell, nbors_father_cells, nbors_father_grids, 1, ilevel)
    grid_son = son(nbors_father_cells(1,kg(1)))
    if (grid_son <= 0) return
    cell_number = 1 + cell_id(1) + 2*cell_id(2) + 4*cell_id(3)
    target_cell = ICELL_OF(grid_son,cell_number)
    located = target_cell > 0
  end subroutine locate_star_cell

end module stellar_ramses_runtime
