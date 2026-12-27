! Native live state adapter. Species are transported as m_H*n_i, in code
! density units; their sum is never added to rho, metals or the gas energy.
module snrt_chimes_runtime
  use iso_c_binding, only: c_int,c_null_char,c_ptr,c_null_ptr
  use omp_lib, only: omp_get_thread_num
  use amr_commons
  use hydro_commons
  use snrt_chimes
  use dust_iron_photons, only: fe_uv_step
  use snrt_spectral_contract, only: snrt_chimes_band_enabled,snrt_chimes_bank_sha256, &
       snrt_chimes_cold_enabled,snrt_chimes_molecular_sha256,snrt_chimes_transition_enabled, &
       snrt_chimes_d03_absorption_enabled,snrt_spectral_contract_diagnostic_allowed
  use snrt_thermochemistry, only: snrt_secondary_tables_loaded,snrt_secondary_tables_load_from_environment
  use snrt_atomic_cooling, only: atomic_mh
  use dust_composition_optics, only: d03_ng,d03_band_abs,d03_band_transport,d03_radius_cm,d03_solid_density
  use snrt_moving_scatter, only: snrt_moving_scatter_cell,snrt_scatter_c
  use dust_phase_state, only: dust_dynamics_enabled,dust_phase_kinetic
  use dust_mass_physics, only: dust_chimes_enabled,dust_gas_elements,olivine_fraction,dust_iron_enabled, &
       dust_pah_enabled,dust_pah_nstate,dust_pah_hc,dust_pah_charged,dust_pah_solid_charge,dust_pah_inventory
  use dust_mass_physics, only: dust_condensation,dust_growth,dust_sputtering,dust_sn_shocks, &
       dust_sublimation,dust_coagulation,dust_shattering,dust_two_size_enabled
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  private
  public::chimes_live_initialize,chimes_live_identity,chimes_prepare_level
  integer,parameter,public::chimes_live_identity_n=32*(chimes_ng+1)+4
  public::chimes_live_restart_compatible
  integer,parameter::chimes_algorithm_index=chimes_live_identity_n-3
  integer,parameter::igm_hydrogen=1,igm_helium=2,igm_subkelvin=4
  real(dp),parameter::igm_identity_offset=8d0,dark_fast_identity_offset=10d0
  public::chimes_initialize_hierarchy
  public::chimes_consistent_carriers
  public::chimes_cell_state,chimes_grain_budget,chimes_live_capacity,chimes_live_stage
  public::chimes_live_band_stage
  public::chimes_live_band_dust_stage
  public::chimes_live_molecular_stage
  public::chimes_live_cold_stage
  public::chimes_live_grain_scatter
  public::chimes_live_fe_uv_stage
  real(dp),parameter::mass_number(11)=[1d0,4d0,12d0,14d0,16d0,20d0,24d0,28d0,32d0,40d0,56d0]
  logical,save::ready=.false.
  logical,save::capture_one_enabled=.false.
  integer,save::primordial_igm_mode=0
  logical,save::dark_fast_enabled=.false.
  integer,save::capture_one_done=0
  type(c_ptr),save::band_handle=c_null_ptr
  type(c_ptr),save::molecular_handle=c_null_ptr
contains
  real(dp) function cell_solid_charge(cell,staged_row) result(q)
    integer,intent(in)::cell
    real(dp),optional,intent(in)::staged_row(:)
    q=0
    if(.not.dust_pah_charged())return
    if(present(staged_row))then
       q=dust_pah_solid_charge(staged_row(idust_pah:idust_pah+dust_pah_nstate()-1),atomic_mh)
    else
       q=dust_pah_solid_charge(uold(cell,idust_pah:idust_pah+dust_pah_nstate()-1),atomic_mh)
    endif
  end function
  subroutine chimes_consistent_carriers(values,target_mass,mixed_flux,restore_total_metals)
    ! Normalize donor carriers before a two-sided HLL/LLF flux. For a mixed
    ! flux, independent carriers already have the correct mass: only derive
    ! the dependent element and dust inventories, avoiding division by a
    ! potentially vanishing net flux. Single-donor fluxes may be signed.
    ! imetal holds the independently reconstructed untracked metal fraction
    ! or flux until the final call restores the total-metal flux.
    real(dp),intent(inout)::values(nvar)
    real(dp),optional,intent(in)::target_mass
    logical,optional,intent(in)::mixed_flux,restore_total_metals
    real(dp)::elements(11),total,factor,hc(2),mass,untracked_metals
    integer::status
    logical::derive_only
    if(.not.dust_chimes_enabled())return
    status=chimes_nuclear_sums(values(ichimes:ichimes+chimes_ns-1),elements)
    if(status/=0)error stop 'CHIMES carrier nuclear sum failed'
    derive_only=.false.
    if(present(mixed_flux))derive_only=mixed_flux
    factor=1d0
    untracked_metals=values(imetal)
    if(.not.derive_only)then
       mass=values(1)
       if(present(target_mass))mass=target_mass
       total=sum(elements*mass_number)+sum(values(idust_bins:idust_bins+3))+untracked_metals
       if(dust_iron_enabled())total=total+sum(values(idust_iron:idust_iron+1))
       if(dust_pah_enabled())total=total+sum(values(idust_pah:idust_pah+dust_pah_nstate()-1))
       if(total==0)then
          if(mass/=0)error stop 'CHIMES nonzero mass with zero carrier sum'
          return
       endif
       factor=mass/total
       if(factor<0.or..not.ieee_is_finite(factor))then
          write(*,*)'CHIMES invalid carrier normalization: rank, mass, total, factor',myid,mass,total,factor
          error stop 'CHIMES invalid carrier normalization'
       endif
    endif
    values(ichimes:ichimes+chimes_ns-1)=factor*values(ichimes:ichimes+chimes_ns-1)
    values(idust:idust+10)=factor*values(idust:idust+10)
    values(idust_species)=sum(values(idust_bins:idust_bins+1))
    values(idust_species+1)=sum(values(idust_bins+2:idust_bins+3))
    values(idust)=sum(values(idust_species:idust_species+1))
    elements=factor*elements*mass_number+olivine_fraction*values(idust_species+1)
    elements(3)=elements(3)+values(idust_species)
    if(dust_iron_enabled())then
       values(idust_iron:idust_iron+1)=factor*values(idust_iron:idust_iron+1)
       values(idust)=values(idust)+sum(values(idust_iron:idust_iron+1))
       elements(11)=elements(11)+sum(values(idust_iron:idust_iron+1))
    endif
    values(ichem:ichem+10)=elements
    if(dust_pah_enabled())then
       values(idust_pah:idust_pah+dust_pah_nstate()-1)=factor*values(idust_pah:idust_pah+dust_pah_nstate()-1)
       hc=dust_pah_inventory(values(idust_pah:idust_pah+dust_pah_nstate()-1))
       elements(1)=elements(1)+hc(1)
       elements(3)=elements(3)+hc(2)
       values(ichem:ichem+10)=elements
    endif
    values(imetal)=factor*untracked_metals
    if(present(restore_total_metals))then
       if(restore_total_metals)values(imetal)=values(imetal)+sum(elements(3:11))
    endif
  end subroutine

  subroutine chimes_live_initialize(ierr)
    integer,intent(out)::ierr
    character(len=500)::main,dir,paths(chimes_ng)
    character(len=16)::capture_env,primordial_env,dark_env
    character(len=2)::number
    integer::i,n,status,nreaction,nshell
    character(len=64)::bank_hash
    real(dp)::bank_identity(32)
    ierr=0
    if(ready.or..not.dust_chimes_enabled())return
    ! Fresh hierarchy initialization and restart identity reads can precede
    ! the first RT step. Load the same pinned FS contract before the C
    ! receiver is initialized; never lazy-load from an OpenMP cell callback.
    if(.not.snrt_secondary_tables_loaded)then
       call snrt_secondary_tables_load_from_environment(ierr)
       if(ierr/=0)return
    endif
    ierr=1
    call get_environment_variable('SNRT_CHIMES_PRIMORDIAL_IGM',primordial_env,status=status)
    primordial_igm_mode=0
    if(status/=1)then
       if(status/=0)return
       select case(trim(primordial_env))
       case('0')
       case('1')
          primordial_igm_mode=igm_hydrogen
       case('2')
          primordial_igm_mode=igm_helium
       case('4')
          primordial_igm_mode=igm_subkelvin
       case default
          return
       end select
    endif
    if(primordial_igm_mode>0)then
       if(.not.cosmo.or.haardt_madau.or..not.snrt_chimes_transition_enabled().or.dust_dynamics_enabled())then
          if(myid==1)write(*,*)'SNRT_CHIMES_PRIMORDIAL_IGM requires cosmology, no UV background and static dust transition chemistry'
          return
       endif
    endif
    call get_environment_variable('SNRT_CHIMES_DARK_FAST',dark_env,status=status)
    dark_fast_enabled=.false.
    if(status/=1)then
       if(status/=0.or.(trim(dark_env)/='0'.and.trim(dark_env)/='1'))return
       dark_fast_enabled=trim(dark_env)=='1'
    endif
    if(dark_fast_enabled.and.primordial_igm_mode==0)then
       if(myid==1)write(*,*)'SNRT_CHIMES_DARK_FAST requires SNRT_CHIMES_PRIMORDIAL_IGM=1, 2 or 4'
       return
    endif
    call get_environment_variable('SNRT_CHIMES_MAIN_DATA',main,length=n,status=status)
    if(status/=0.or.n<1.or.n>=len(main))return
    call get_environment_variable('SNRT_CHIMES_GROUP_DIR',dir,length=n,status=status)
    if(status/=0.or.n<1.or.n+15>=len(dir))return
    do i=1,chimes_ng
       write(number,'(I2.2)')i
       paths(i)=trim(dir)//'/group_'//number//'.hdf5'//c_null_char
    enddo
    ierr=chimes_initialize(trim(main)//c_null_char,chimes_ng,paths,500)
    if(ierr==0.and.dark_fast_enabled)then
       ierr=chimes_set_dark_fast(1_c_int)
       if(ierr/=0.and.myid==1)write(*,*)'SNRT_CHIMES_DARK_FAST requires the CPU chemistry backend'
    endif
    if(ierr==0.and.dust_pah_charged())then
       if(chimes_charge_supported()/=1)ierr=1
    endif
    if(ierr==0.and.snrt_chimes_band_enabled())then
       ierr=1
       ! Old spectral modes keep fixed masses. Kind7 also admits the existing
       ! mass/size operator, before opacity is reconstructed.
       if(dust_iron_enabled().or.dust_pah_enabled())return
       if(.not.snrt_chimes_transition_enabled())then
          if(dust_dynamics_enabled())return
          if(any(dust_condensation/=0).or.dust_sn_shocks.or.trim(dust_sublimation)/='none')return
          if(dust_growth.or.dust_sputtering.or.dust_coagulation.or.dust_shattering)return
       endif
       call get_environment_variable('SNRT_CHIMES_BAND_TABLE',main,length=n,status=status)
       if(status/=0.or.n<1.or.n>=len(main))return
       ierr=chimes_band_load(trim(main)//c_null_char,band_handle,nreaction,nshell,bank_identity)
       if(ierr/=0)return
       do i=1,32
          write(bank_hash(2*i-1:2*i),'(Z2.2)')nint(bank_identity(i))
       enddo
       ! Hex from Z editing is uppercase; normalize before exact binding.
       do i=1,64
          n=iachar(bank_hash(i:i))
          if(n>=iachar('A').and.n<=iachar('F'))bank_hash(i:i)=achar(n+32)
       enddo
       if(bank_hash/=snrt_chimes_bank_sha256.or.nreaction/=311.or.nshell/=682)then
          call chimes_band_free(band_handle);band_handle=c_null_ptr;ierr=1;return
       endif
       if(snrt_chimes_cold_enabled())then
          if(.not.dust_two_size_enabled())then
             ierr=1;return
          endif
          call get_environment_variable('SNRT_CHIMES_MOLECULAR_TABLE',main,length=n,status=status)
          if(status/=0.or.n<1.or.n>=len(main))then
             ierr=1;return
          endif
          ierr=chimes_molecular_load(trim(main)//c_null_char,molecular_handle,bank_identity)
          if(ierr/=0)return
          do i=1,32
             write(bank_hash(2*i-1:2*i),'(Z2.2)')nint(bank_identity(i))
          enddo
          do i=1,64
             n=iachar(bank_hash(i:i))
             if(n>=iachar('A').and.n<=iachar('F'))bank_hash(i:i)=achar(n+32)
          enddo
          if(bank_hash/=snrt_chimes_molecular_sha256)then
             call chimes_molecular_free(molecular_handle);molecular_handle=c_null_ptr;ierr=1;return
          endif
       endif
    endif
    if(ierr==0.and.snrt_chimes_transition_enabled())then
       if(chimes_transition_supported()/=1)ierr=1
       if(primordial_igm_mode>0.and.chimes_primordial_boundary_supported()/=1)then
          if(myid==1)write(*,*)'SNRT_CHIMES_PRIMORDIAL_IGM requires chimes_low_temperature_root.patch'
          ierr=1
       endif
    endif
    if(ierr==0)then
       capture_env=''
       call get_environment_variable('SNRT_CHIMES_CAPTURE_ONE',capture_env,status=status)
       capture_one_enabled=status==0.and.trim(capture_env)/=''.and.trim(capture_env)/='0'
       ready=.true.
    endif
  end subroutine

  subroutine chimes_live_identity(values,ierr)
    real(dp),intent(out)::values(chimes_live_identity_n)
    integer,intent(out)::ierr
    values=0
    call chimes_live_initialize(ierr)
    if(ierr/=0)return
    ierr=chimes_identity(values(1:chimes_live_identity_n-4))
    ! Version fixes local shielding, first-order transport/chemistry split,
    ! translational EOS, zero additional CR ionization, optically thin
    ! unresolved fluorescent/cascade cooling (not injected into dust IR).
    ! Version 4 adds up to two tighter-tolerance retries of nucleus/charge
    ! failures, always from the original cell input and with unchanged gates.
    values(chimes_algorithm_index:chimes_live_identity_n)= &
         [4d0,real(ichimes,dp),atomic_mh,chimes_boltzmann()]
    if(snrt_chimes_band_enabled())values(chimes_algorithm_index)=5d0
    if(snrt_chimes_cold_enabled())values(chimes_algorithm_index)=6d0
    if(snrt_chimes_transition_enabled())values(chimes_algorithm_index)=7d0
    if(primordial_igm_mode>0)values(chimes_algorithm_index)=igm_identity_offset+primordial_igm_mode
    if(dark_fast_enabled)values(chimes_algorithm_index)=values(chimes_algorithm_index)+dark_fast_identity_offset
  end subroutine

  pure logical function chimes_live_restart_compatible(saved,current) result(compatible)
    real(dp),intent(in)::saved(chimes_live_identity_n),current(chimes_live_identity_n)
    real(dp),parameter::hydrogen_identity=igm_identity_offset+igm_hydrogen
    real(dp),parameter::subkelvin_identity=igm_identity_offset+igm_subkelvin
    real(dp)::old_algorithm,new_algorithm

    compatible=all(saved==current)
    if(compatible)return
    ! Mode 4 extends mode 1's admission domain, with the same equations on
    ! every state mode 1 admitted. The transition is one-way and must retain
    ! every table, field offset, precision constant and solver setting.
    old_algorithm=saved(chimes_algorithm_index)
    new_algorithm=current(chimes_algorithm_index)
    compatible=(old_algorithm==hydrogen_identity.and.new_algorithm==subkelvin_identity).or. &
         (old_algorithm==hydrogen_identity+dark_fast_identity_offset.and. &
          new_algorithm==subkelvin_identity+dark_fast_identity_offset)
    if(.not.compatible)return
    compatible=all(saved(:chimes_algorithm_index-1)==current(:chimes_algorithm_index-1)).and. &
         all(saved(chimes_algorithm_index+1:)==current(chimes_algorithm_index+1:))
  end function

  subroutine chimes_cell_state(cell,grains,state,elements,ierr,previous_state,metallic_iron,pah_hc, &
       staged_row,transported_state)
    integer,intent(in)::cell
    real(dp),intent(in)::grains(2)
    real(dp),intent(out)::state(chimes_ns),elements(11)
    integer,intent(out)::ierr
    real(dp)::gas(11),solid_fe,solid_pah(2),total_elements(11),roundoff_scale(11),solid_elements(11)
    real(dp),optional,intent(in)::previous_state(chimes_ns)
    real(dp),optional,intent(in)::metallic_iron
    real(dp),optional,intent(in)::pah_hc(2)
    real(dp),optional,intent(in)::staged_row(:)
    logical,optional,intent(in)::transported_state
    real(dp)::row(nvar_all),solid_mass(11),chemistry_elements(11),chemistry_mass(11)
    real(dp)::residual_mass(11),carrier_scale(11),closure_bound(11)
    integer::chemistry_status,e
    logical::allow_transport_residual
    state=0;elements=0;ierr=1
    if(.not.ready.or.ichimes<1.or.ichimes+chimes_ns-1>nvar)return
    row=uold(cell,1:nvar_all)
    if(present(staged_row))then
       if(size(staged_row)/=nvar.and.size(staged_row)/=nvar_all)return
       row(1:size(staged_row))=staged_row
    endif
    if(any(.not.ieee_is_finite(row)).or.row(1)<=0)return
    solid_fe=0
    if(dust_iron_enabled())then
       if(any(row(idust_iron:idust_iron+1)<0))return
       solid_fe=sum(row(idust_iron:idust_iron+1))
    endif
    if(present(metallic_iron))solid_fe=metallic_iron
    solid_pah=0
    if(dust_pah_enabled())then
       if(any(row(idust_pah:idust_pah+dust_pah_nstate()-1)<0))return
       solid_pah=dust_pah_inventory(row(idust_pah:idust_pah+dust_pah_nstate()-1))
    endif
    if(present(pah_hc))solid_pah=pah_hc
    call dust_gas_elements(row(ichem:ichem+10),grains,gas,ierr,solid_fe,solid_pah)
    if(ierr/=0)return
    allow_transport_residual=.false.
    if(present(transported_state))allow_transport_residual=transported_state.and..not.present(staged_row)
    if(allow_transport_residual)then
       ! ichem stores gas+dust in one double. If a gas element is far below
       ! one ULP of the independently transported solid carrier, total-solid
       ! subtraction cannot recover it. Use the co-transported CHIMES species
       ! inventory only when the chemical reservoir is sub-ULP, the raw
       ! residual is unresolved (or a negative subtraction residue), and the
       ! discrepancy fits a four-ULP operation bound. Neither mass carrier nor
       ! species state is modified, and the CHIMES acceptance gates stay strict.
       solid_mass=olivine_fraction*grains(2)
       solid_mass(3)=solid_mass(3)+grains(1)
       if(dust_iron_enabled())solid_mass(11)=solid_mass(11)+solid_fe
       if(dust_pah_enabled())then
          solid_mass(1)=solid_mass(1)+solid_pah(1)
          solid_mass(3)=solid_mass(3)+solid_pah(2)
       endif
       residual_mass=row(ichem:ichem+10)-solid_mass
       chemistry_elements=0d0
       chemistry_status=1
       if(all(row(ichimes:ichimes+chimes_ns-1)>=0d0)) &
            chemistry_status=chimes_nuclear_sums(row(ichimes:ichimes+chimes_ns-1),chemistry_elements)
       if(chemistry_status==0)then
          chemistry_mass=chemistry_elements*mass_number
          carrier_scale=max(abs(row(ichem:ichem+10)),abs(solid_mass))
          do e=1,11
             if(carrier_scale(e)<=0d0)cycle
             closure_bound(e)=min(64d0*epsilon(1d0)* &
                  max(carrier_scale(e),abs(chemistry_mass(e)),tiny(1d0)), &
                  4d0*spacing(carrier_scale(e)))
             if((residual_mass(e)<=0d0.or.abs(residual_mass(e))<spacing(carrier_scale(e))).and. &
                  abs(chemistry_mass(e))<spacing(carrier_scale(e)).and. &
                  abs(residual_mass(e)-chemistry_mass(e))<=closure_bound(e))then
                  gas(e)=chemistry_mass(e)
             endif
          enddo
       endif
    endif
    elements=gas/mass_number
    total_elements=row(ichem:ichem+10)/mass_number
    solid_elements=max(0d0,total_elements-elements)
    roundoff_scale=max(total_elements,solid_elements,elements)
    if(elements(1)<=0)then
       ierr=1;return
    endif
    if(all(row(ichimes:ichimes+chimes_ns-1)==0d0).and.nrestart>0)then
       ierr=1;return
    endif
    ! Feedback adds neutral atoms; dust destruction returns neutral atoms.
    ! For an evolved cell, preserve the transported ion/molecular state.
    ! Hydro transport can leave sub-ulp negative atomic residues in depleted
    ! gas-phase Si/Fe while the element remains in dust. Permit only a summed
    ! 512-epsilon atomic debit relative to the full gas+solid inventory here;
    ! direct CHIMES reconciliation and negative-electron/molecular checks stay strict.
    if(present(previous_state))then
       ierr=chimes_reconcile_transported(elements,roundoff_scale,previous_state, &
            cell_solid_charge(cell,row),state)
    else
       ierr=chimes_reconcile_transported(elements,roundoff_scale, &
            row(ichimes:ichimes+chimes_ns-1),cell_solid_charge(cell,row),state)
    endif
  end subroutine

  subroutine chimes_grain_budget(cell,elements,ierr)
    integer,intent(in)::cell
    real(dp),intent(out)::elements(11)
    integer,intent(out)::ierr
    real(dp)::locked(11)
    elements=uold(cell,ichem:ichem+10)
    ierr=chimes_locked(uold(cell,ichimes:ichimes+chimes_ns-1),locked)
    if(ierr/=0)return
    ! H is not a C/olivine growth donor. Size exchange uses total hydrogen
    ! nuclei, including H2, not the molecular-depleted accretion reservoir.
    ! Apply to every CHIMES mass path, not only the spectral comparison.
    locked(1)=0
    elements=elements-locked*mass_number
    if(any(elements<0))ierr=1
  end subroutine

  real(dp) function chimes_live_capacity(state,density_unit) result(cv)
    real(dp),intent(in)::state(chimes_ns),density_unit
    cv=1.5d0*chimes_boltzmann()*sum(state)*density_unit/atomic_mh
  end function

  subroutine chimes_prepare_level(ilevel,synchronize)
    integer,intent(in)::ilevel
    logical,optional,intent(in)::synchronize
    integer::ind,i,cell,k,n,bad,all_bad,status,info,first_bad_cell,first_bad_status,chem_status,s
    integer,allocatable::cells(:)
    real(dp),allocatable::stage(:,:)
    real(dp)::elements(11),first_bad_emin,first_bad_emax,chem_elements(11),chem_charge
    include 'mpif.h'
    if(.not.dust_chimes_enabled())return
    call chimes_live_initialize(status)
    ! Serial level boundary: update the proper CMB before private cell solves.
    ! This is derived from the restored AMR clock, not independent restart state.
    if(status==0)status=chimes_set_expansion(merge(aexp,1d0,cosmo))
    bad=merge(0,1,status==0);k=0;first_bad_cell=0;first_bad_status=0
    first_bad_emin=0;first_bad_emax=0
    n=active(ilevel)%ngrid*twotondim
    allocate(cells(n),stage(chimes_ns,n))
    if(bad==0)then
       do ind=1,twotondim
          do i=1,active(ilevel)%ngrid
             cell=ICELL_OF(active(ilevel)%igrid(i),ind)
             if(son(cell)/=0)cycle
             k=k+1;cells(k)=cell
          enddo
       enddo
       ! Each reconciliation reads an independent cell and writes only its
       ! private stage column. Keep publication and MPI admission collective.
!$omp parallel do schedule(static) private(cell,status,elements) reduction(max:bad)
       do i=1,k
          cell=cells(i)
          call chimes_cell_state(cell,uold(cell,idust_species:idust_species+1),stage(:,i),elements,status, &
               transported_state=.true.)
          if(status/=0)then
             bad=1
!$omp critical(chimes_prepare_first_failure)
             if(first_bad_cell==0)then
                first_bad_cell=cell;first_bad_status=status
                first_bad_emin=minval(elements);first_bad_emax=maxval(elements)
             endif
!$omp end critical(chimes_prepare_first_failure)
          endif
       enddo
!$omp end parallel do
    endif
    call MPI_ALLREDUCE(bad,all_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(all_bad/=0.or.info/=0)then
       if(myid==1.and.first_bad_cell>0)write(*,*) &
            'CHIMES_PREP_FIRST_FAILURE cell/status/nH/element_minmax/state_minmax=',first_bad_cell, &
            first_bad_status,uold(first_bad_cell,1),first_bad_emin,first_bad_emax, &
            minval(uold(first_bad_cell,ichimes:ichimes+chimes_ns-1)), &
            maxval(uold(first_bad_cell,ichimes:ichimes+chimes_ns-1))
       if(myid==1.and.first_bad_cell>0)then
          chem_status=chimes_budget(uold(first_bad_cell,ichimes:ichimes+chimes_ns-1), &
               chem_elements,chem_charge)
          write(*,*)'CHIMES_PREP_FAILURE_BUDGET status/charge/solid_charge=', &
               chem_status,chem_charge,cell_solid_charge(first_bad_cell)
          do s=1,chimes_ns
             if(uold(first_bad_cell,ichimes+s-1)<0d0)write(*,*) &
                  'CHIMES_PREP_NEGATIVE_SPECIES index/value=',s,uold(first_bad_cell,ichimes+s-1)
          enddo
       endif
       if(myid==1)write(*,*)'ERROR: CHIMES element/transport/source reconciliation failed'
       call MPI_ABORT(MPI_COMM_WORLD,31,info)
    endif
    ! cells(:k) contains each leaf exactly once, so publication is disjoint.
!$omp parallel do schedule(static)
    do i=1,k
       uold(cells(i),ichimes:ichimes+chimes_ns-1)=stage(:,i)
    enddo
!$omp end parallel do
    deallocate(cells,stage)
    if(present(synchronize))then
       if(synchronize)then
          do i=ichimes,ichimes+chimes_ns-1
             call make_virtual_fine_dp(uold(1,i),ilevel)
          enddo
       endif
    endif
  end subroutine

  subroutine chimes_initialize_hierarchy()
    integer::ilevel,i,ind,cell,status,bad,all_bad,info,state_status,budget_status,first_bad_cell,s,bad_element
    real(dp)::elements(11),measured(11),state(chimes_ns),q,charge_residual,relative_error(11),absolute_error(11),ledger_abs_floor
    include 'mpif.h'
    if(.not.dust_chimes_enabled())return
    if(nrestart>0)then
       ! A checkpoint already contains the physical state and coarse/fine
       ! update phase. Validate it without an extra reconciliation or hydro
       ! restriction: either can change the restart trajectory.
       call chimes_live_initialize(status)
       bad=merge(0,1,status==0);first_bad_cell=0
       if(bad==0)then
          do ilevel=levelmin,nlevelmax
             do ind=1,twotondim
                do i=1,active(ilevel)%ngrid
                   cell=ICELL_OF(active(ilevel)%igrid(i),ind)
                   if(son(cell)/=0)cycle
                   call chimes_cell_state(cell,uold(cell,idust_species:idust_species+1),state,elements,state_status)
                   budget_status=chimes_budget(uold(cell,ichimes:ichimes+chimes_ns-1),measured,q)
                   absolute_error=abs(measured-elements)
                   relative_error=absolute_error/max(abs(elements),1d-30)
                   ! For trace elements, total-minus-solid subtraction can leave
                   ! a sub-ulp target while the species budget is exactly zero.
                   ! Anchor only this restart identity check's absolute floor to
                   ! the H number density; this neither repairs nor changes state.
                   ledger_abs_floor=64d0*epsilon(1d0)*max(elements(1),1d-30)
                   charge_residual=q+cell_solid_charge(cell)
                   if(state_status/=0.or.budget_status/=0.or. &
                        any(absolute_error>max(1d-8*max(abs(elements),1d-30),ledger_abs_floor)).or. &
                        abs(charge_residual)>1d-10*max(elements(1),1d-30))then
                      bad=1
                      if(first_bad_cell==0)then
                         first_bad_cell=cell;bad_element=maxloc(relative_error,dim=1)
                         write(*,*)'CHIMES_RESTART_LEDGER_DETAIL cell/level/state_status/budget_status=', &
                              cell,ilevel,state_status,budget_status
                         write(*,*)'CHIMES_RESTART_LEDGER_ERROR max_relative/element/max_absolute/floor/charge/solid=', &
                              maxval(relative_error),bad_element,maxval(absolute_error),ledger_abs_floor, &
                              charge_residual,cell_solid_charge(cell)
                         write(*,*)'CHIMES_RESTART_LEDGER_ELEMENT target=',elements
                         write(*,*)'CHIMES_RESTART_LEDGER_ELEMENT measured=',measured
                         write(*,*)'CHIMES_RESTART_LEDGER_STATE stored_minmax=', &
                              minval(uold(cell,ichimes:ichimes+chimes_ns-1)), &
                              maxval(uold(cell,ichimes:ichimes+chimes_ns-1))
                         do s=1,chimes_ns
                            if(uold(cell,ichimes+s-1)<0d0)write(*,*) &
                                 'CHIMES_RESTART_LEDGER_NEGATIVE_SPECIES index/value=',s, &
                                 uold(cell,ichimes+s-1)
                         enddo
                      endif
                   endif
                enddo
             enddo
          enddo
       endif
       call MPI_ALLREDUCE(bad,all_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
       if(all_bad/=0.or.info/=0)then
          if(myid==1)write(*,*)'ERROR: restart chemical state violates its element/charge ledger'
          call MPI_ABORT(MPI_COMM_WORLD,31,info)
       endif
       return
    endif
    do ilevel=nlevelmax,levelmin,-1
       call chimes_prepare_level(ilevel)
       call upload_fine(ilevel)
       do i=ichimes,ichimes+chimes_ns-1
          call make_virtual_fine_dp(uold(1,i),ilevel)
       enddo
    enddo
  end subroutine

  subroutine chimes_live_band_stage(cell,sd,sv,dt,length,td,chat,nd,number,radiation_energy, &
       state,energy,next_number,next_energy,ledger,ierr,staged_row)
    integer,intent(in)::cell,nd
    real(dp),intent(in)::sd,sv,dt,length,td,chat,number(nd,chimes_ng),radiation_energy(nd,chimes_ng)
    real(dp),intent(out)::state(chimes_ns),energy,next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(9)
    integer,intent(out)::ierr
    real(dp),optional,intent(in)::staged_row(:)
    real(dp)::row(nvar_all)
    real(dp)::old(chimes_ns),elements(11),abundance(chimes_ns),new(chimes_ns),controls(9)
    real(dp)::nonthermal,nh,t,cv
    row=uold(cell,1:nvar_all)
    if(present(staged_row))then
       if(size(staged_row)/=nvar.and.size(staged_row)/=nvar_all)return
       row(1:size(staged_row))=staged_row
    endif
    state=0;energy=row(ndim+2);next_number=number;next_energy=radiation_energy;ledger=0;ierr=1
    if(.not.ready.or..not.snrt_chimes_band_enabled())return
    if(any(row(idust:idust+10)/=0))return
    call chimes_cell_state(cell,[0d0,0d0],old,elements,ierr,staged_row=row)
    if(ierr/=0)return
    state=old
    nonthermal=.5d0*sum(row(2:ndim+1)**2)/row(1)+magnetic_energy(row)
#if NENER>0
    nonthermal=nonthermal+sum(row(inener:inener+NENER-1))
#endif
    cv=chimes_live_capacity(old,sd)
    ierr=1
    if(cv<=0)return
    t=(energy-nonthermal)*sd*sv**2/cv
    nh=elements(1)*sd/atomic_mh;abundance=old/elements(1)
    controls=[nh,t,td,dt,length,0d0,1d0,0d0,chat]
    ierr=chimes_cell_band_hot_atomic(band_handle,nd,controls,elements/elements(1),abundance,0d0, &
         number,radiation_energy,t,new,next_number,next_energy,ledger)
    if(ierr/=0)return
    state=new*elements(1)
    energy=nonthermal+chimes_live_capacity(state,sd)*t/(sd*sv**2)
    if(.not.ieee_is_finite(energy))ierr=1
  end subroutine

  subroutine chimes_live_band_dust_stage(cell,sd,sv,dt,length,td,chat,nd,number,radiation_energy, &
       state,energy,next_number,next_energy,ledger,grain_number,grain_energy,ierr,staged_row)
    ! Restricted 25-group diagnostic receiver: native atomic CHIMES opacity
    ! competes in the same CVODE node solve with D03 absorption.  It reports
    ! the two capture channels separately and leaves dust material commit to
    ! the caller's absorption-only M5 material transaction.
    integer,intent(in)::cell,nd
    real(dp),intent(in)::sd,sv,dt,length,td,chat,number(nd,chimes_ng),radiation_energy(nd,chimes_ng)
    real(dp),intent(out)::state(chimes_ns),energy,next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(9)
    real(dp),intent(out)::grain_number(chimes_ng),grain_energy(chimes_ng)
    integer,intent(out)::ierr
    real(dp),optional,intent(in)::staged_row(:)
    real(dp)::row(nvar_all),old(chimes_ns),elements(11),abundance(chimes_ns),new(chimes_ns),controls(9)
    real(dp)::alpha(128,chimes_ng),bins(4)
    real(dp)::nonthermal,nh,thermal,t,cv,grain_n(chimes_ng),grain_e(chimes_ng)
    integer::b

    row=uold(cell,1:nvar_all)
    if(present(staged_row))then
       if(size(staged_row)/=nvar.and.size(staged_row)/=nvar_all)return
       row(1:size(staged_row))=staged_row
    endif
    state=0;energy=row(ndim+2);next_number=number;next_energy=radiation_energy;ledger=0
    grain_number=0;grain_energy=0;ierr=1
    if(.not.ready.or..not.snrt_chimes_band_enabled().or..not.snrt_chimes_d03_absorption_enabled())return
    if(.not.snrt_spectral_contract_diagnostic_allowed.or.nd<1.or.nd>720)return
    if(dust_iron_enabled().or.dust_pah_enabled().or.dust_dynamics_enabled())return
    if(.not.dust_two_size_enabled())return
    if(idust<1.or.idust_bins<1.or.idust_bins+3>nvar.or.idust_species<1.or.idust_species+1>nvar)return
    if(any(row(idust_bins:idust_bins+3)<0).or.any(row(idust_species:idust_species+1)<0))return
    if(any(dust_condensation/=0).or.dust_growth.or.dust_sputtering.or.dust_sn_shocks.or. &
         dust_coagulation.or.dust_shattering.or.trim(dust_sublimation)/='none')return

    bins=row(idust_bins:idust_bins+3)*sd
    alpha=0
    do b=1,4
       alpha=alpha+bins(b)*d03_band_abs(:,:,b)
    enddo
    ! Chemical and grain carriers here are RAMSES code-unit mass densities;
    ! only opacity construction above converts the grain bins to cgs.
    call chimes_cell_state(cell,row(idust_species:idust_species+1),old,elements,ierr,staged_row=row)
    if(ierr/=0)return
    ierr=1
    if(elements(1)<=0.or.sd<=0.or.sv<=0)return
    nonthermal=.5d0*sum(row(2:ndim+1)**2)/row(1)+magnetic_energy(row)
#if NENER>0
    nonthermal=nonthermal+sum(row(inener:inener+NENER-1))
#endif
    thermal=(row(ndim+2)-nonthermal)*sd*sv**2
    cv=chimes_live_capacity(old,sd)
    if(thermal<=0.or.cv<=0)return
    t=thermal/cv
    if(t<=1d5.or.t>1d9)return
    nh=elements(1)*sd/atomic_mh;abundance=old/elements(1)
    controls=[nh,t,td,dt,length,0d0,1d0,0d0,chat]
    ierr=chimes_cell_band_hot_atomic(band_handle,nd,controls,elements/elements(1),abundance,0d0, &
         number,radiation_energy,t,new,next_number,next_energy,ledger,alpha,grain_n,grain_e)
    if(ierr/=0)return
    state=new*elements(1)
    energy=nonthermal+chimes_live_capacity(state,sd)*t/(sd*sv**2)
    if(.not.ieee_is_finite(energy).or.any(.not.ieee_is_finite(state)))then
       ierr=1;return
    endif
    grain_number=grain_n;grain_energy=grain_e;ierr=0
  end subroutine chimes_live_band_dust_stage

  subroutine chimes_live_cold_stage(cell,sd,sv,dt,length,td,chat,nd,number,radiation_energy, &
       state,energy,next_number,next_energy,ledger,grain_number,grain_energy,ierr,event_info, &
       staged_row,directions,phase_energy,phase_moment,emitted_number,emitted_energy,emission_weights,dark_interval_trial)
    integer,intent(in)::cell,nd
    real(dp),intent(in)::sd,sv,dt,length,td,chat,number(nd,chimes_ng),radiation_energy(nd,chimes_ng)
    real(dp),intent(inout)::state(chimes_ns),energy,next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(11)
    real(dp),intent(inout)::grain_number(chimes_ng),grain_energy(chimes_ng)
    integer,intent(out)::ierr
    real(dp),optional,intent(inout)::event_info(2)
    logical,optional,intent(in)::dark_interval_trial
    real(dp),optional,intent(in)::staged_row(:),directions(3,nd)
    real(dp),optional,intent(in)::emitted_number(chimes_ng),emitted_energy(chimes_ng),emission_weights(nd)
    real(dp),optional,intent(inout)::phase_energy(chimes_ng,4),phase_moment(3,4)
    ierr=1
    if(.not.snrt_chimes_cold_enabled())return
    call chimes_live_molecular_stage(cell,band_handle,molecular_handle,sd,sv,dt,length,td,chat,nd, &
         number,radiation_energy,state,energy,next_number,next_energy,ledger,grain_number,grain_energy,ierr,event_info, &
         staged_row,directions,phase_energy,phase_moment,emitted_number,emitted_energy,emission_weights,dark_interval_trial)
  end subroutine

  subroutine chimes_live_molecular_stage(cell,atomic_bank,molecular_bank,sd,sv,dt,length,td,chat,nd, &
       number,radiation_energy,state,energy,next_number,next_energy,ledger,grain_number,grain_energy,ierr,event_info, &
       staged_row,directions,phase_energy,phase_moment,emitted_number,emitted_energy,emission_weights,dark_interval_trial)
    ! Caller-owned handles must be loaded/bound before threaded cell work.
    ! This adapter does not select a model or publish uold/radiation. The
    ! driver must disable transport absorption and stage IR before commit.
    integer,intent(in)::cell,nd
    type(c_ptr),intent(in)::atomic_bank,molecular_bank
    real(dp),intent(in)::sd,sv,dt,length,td,chat,number(nd,chimes_ng),radiation_energy(nd,chimes_ng)
    real(dp),intent(inout)::state(chimes_ns),energy,next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(11)
    real(dp),intent(inout)::grain_number(chimes_ng),grain_energy(chimes_ng)
    integer,intent(out)::ierr
    real(dp),optional,intent(inout)::event_info(2)
    logical,optional,intent(in)::dark_interval_trial
    real(dp),optional,intent(in)::staged_row(:),directions(3,nd)
    real(dp),optional,intent(in)::emitted_number(chimes_ng),emitted_energy(chimes_ng),emission_weights(nd)
    real(dp),optional,intent(inout)::phase_energy(chimes_ng,4),phase_moment(3,4)
    real(dp)::alpha_phase(128,chimes_ng,4),phase_e(chimes_ng,4),phase_p(3,4)
    real(dp)::old(chimes_ns),elements(11),new(chimes_ns),controls(9),bins(4),grains(2),alpha(128,chimes_ng)
    real(dp)::pn(nd,chimes_ng),pe(nd,chimes_ng),budget(11),gn(chimes_ng),ge(chimes_ng),row(nvar_all),staged(chimes_ns)
    real(dp)::nh,cv,t,nonthermal,thermal,area,ratio,surface,proposed_energy,events(2),normalized_solid_charge
    real(dp)::measured(11),charge,locked(11),excess(11),emitted_max(2)
    integer::s,k,j,capture_seen,diag_status,diag_element,receiver_status
    ierr=1
    ! The live Draine/CHIMES dust phase bank is tabulated only on d03_ng
    ! groups. Keep this path unavailable until a matching bank is supplied.
    if(chimes_ng/=d03_ng)return
    if(.not.ready.or..not.allocated(uold))return
    if(cell<lbound(uold,1).or.cell>ubound(uold,1).or.nd<1.or.nd>720)return
    if(any(.not.ieee_is_finite([sd,sv,dt,length,td,chat])).or.sd<=0.or.sv<=0)return
    if(abs(gamma-5d0/3d0)>1d-12)return
    if(.not.dust_two_size_enabled())return
    if(dust_iron_enabled().or.dust_pah_enabled())return
    if(dust_dynamics_enabled().and..not.snrt_chimes_transition_enabled())return
    if(dust_dynamics_enabled().and..not.present(staged_row))return
    if(present(directions).neqv.dust_dynamics_enabled())return
    if(present(emitted_number).and.dust_dynamics_enabled())return
    if(present(phase_energy).neqv.dust_dynamics_enabled())return
    if(present(phase_moment).neqv.dust_dynamics_enabled())return
    if(idust<1.or.idust_bins<1.or.idust_bins+3>nvar.or.idust_species<1.or.idust_species+1>nvar)return
    row=uold(cell,1:nvar_all)
    if(present(staged_row))then
       if(size(staged_row)/=nvar.and.size(staged_row)/=nvar_all)return
       row(1:size(staged_row))=staged_row
    endif
    if(any(.not.ieee_is_finite(row)).or.row(1)<=0)return
    bins=row(idust_bins:idust_bins+3)
    if(any(bins<0))return
    grains=[sum(bins(1:2)),sum(bins(3:4))]
    if(any(abs(grains-row(idust_species:idust_species+1))>1d-8*max(grains,1d-30)))return
    if(abs(sum(grains)-row(idust))>1d-8*max(sum(grains),1d-30))return
    call chimes_cell_state(cell,grains,old,elements,ierr,staged_row=row)
    if(ierr/=0)then
       if(ierr==2)then
          diag_status=chimes_locked(row(ichimes:ichimes+chimes_ns-1),locked)
          if(diag_status==0)then
             excess=max(0d0,locked-elements)
             diag_element=maxloc(excess,dim=1)
             write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,ES13.5,A,ES13.5)') &
                  'SNRT_CHIMES_STATE_RECONCILE_REJECT rank=',myid,' thread=',omp_get_thread_num(), &
                  ' cell=',cell,' status=',ierr,' max_excess_element=',diag_element, &
                  ' locked_excess_nuclei=',excess(diag_element),' target_nuclei=',elements(diag_element)
          else
             write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0)')'SNRT_CHIMES_STATE_RECONCILE_REJECT rank=',myid, &
                  ' thread=',omp_get_thread_num(),' cell=',cell,' status=',ierr,' budget_status=',diag_status
          endif
       endif
       return
    endif
    ierr=1
    nonthermal=.5d0*sum(row(2:ndim+1)**2)/row(1)+magnetic_energy(row)
    if(dust_dynamics_enabled())nonthermal=dust_phase_kinetic(row(1:nvar))+magnetic_energy(row)
#if NENER>0
    nonthermal=nonthermal+sum(row(inener:inener+NENER-1))
#endif
    thermal=(row(ndim+2)-nonthermal)*sd*sv**2
    cv=chimes_live_capacity(old,sd)
    if(cv<=0.or.thermal<=0)return
    nh=elements(1)*sd/atomic_mh;t=thermal/cv
    alpha=0;area=0
    do s=1,2
       do k=1,2
          j=2*(s-1)+k
          alpha_phase(:,:,j)=0d0
          alpha_phase(:,1:d03_ng,j)=bins(j)*sd*d03_band_abs(:,:,j)
          alpha=alpha+alpha_phase(:,:,j)
          area=area+bins(j)*sd*.75d0/(d03_solid_density(s)*d03_radius_cm(k))
       enddo
    enddo
    ! Same C/silicate geometric-area normalization as the existing grey
    ! live receiver. Optical Q is not the catalytic cross section.
    area=area/nh;ratio=sum(grains)/(elements(1)*.01d0);surface=1
    if(ratio>0)surface=area/(1d-21*ratio)
    controls=[nh,t,td,dt,length,ratio,surface,0d0,chat]
    normalized_solid_charge=cell_solid_charge(cell,row)/elements(1)
    ! One real receiver input, only when explicitly requested for a bounded
    ! performance diagnosis. No simulation state or acceptance rule changes.
    if(capture_one_enabled.and.myid==1)then
       !$omp atomic read
       capture_seen=capture_one_done
       if(capture_seen==0)then
          !$omp critical(snrt_chimes_capture_one)
          if(capture_one_done==0)then
             write(*,'(A,3(I0,1X),2(ES24.16E3,1X))') &
                  'SNRT_CHIMES_CAPTURE_META ',myid,cell,nd,sum(number),sum(radiation_energy)
             write(*,'(A,ES24.16E3)')'SNRT_CHIMES_CAPTURE_SOLID_CHARGE ',normalized_solid_charge
             write(*,'(A,*(ES24.16E3,1X))')'SNRT_CHIMES_CAPTURE_CONTROLS ',controls
             write(*,'(A,*(ES24.16E3,1X))')'SNRT_CHIMES_CAPTURE_ELEMENTS ',elements/elements(1)
             write(*,'(A,*(ES24.16E3,1X))')'SNRT_CHIMES_CAPTURE_SPECIES ',old/elements(1)
             flush(6)
             !$omp atomic write
             capture_one_done=1
          endif
          !$omp end critical(snrt_chimes_capture_one)
       endif
    endif
    if(dust_dynamics_enabled())then
    ierr=chimes_cell_band_cold_molecular(atomic_bank,molecular_bank,nd,controls,elements/elements(1), &
         old/elements(1),alpha,number,radiation_energy,t,new,pn,pe,budget,gn,ge, &
         transition=snrt_chimes_transition_enabled(),event_info=events,phase_alpha=alpha_phase, &
         directions=directions,phase_energy=phase_e,phase_moment=phase_p,debug_rank=myid,debug_cell=cell, &
         solid_charge=normalized_solid_charge)
    else
    ierr=chimes_cell_band_cold_molecular(atomic_bank,molecular_bank,nd,controls,elements/elements(1), &
         old/elements(1),alpha,number,radiation_energy,t,new,pn,pe,budget,gn,ge, &
         transition=snrt_chimes_transition_enabled(),event_info=events,debug_rank=myid,debug_cell=cell, &
         solid_charge=normalized_solid_charge,emitted_number=emitted_number,emitted_energy=emitted_energy, &
         emission_weights=emission_weights,dark_interval_trial=dark_interval_trial, &
         primordial_igm=primordial_igm_mode>0,primordial_helium=primordial_igm_mode==igm_helium, &
         primordial_subkelvin=primordial_igm_mode==igm_subkelvin)
    endif
    if(present(dark_interval_trial))then
       if(dark_interval_trial.and.ierr/=0)return
    endif
    if(ierr/=0)then
       receiver_status=ierr
       diag_status=chimes_budget(old/elements(1),measured,charge)
       if(diag_status==0)then
          write(*,'(A,I0,A,I0,A,I0,A,I0,A,9(1X,ES13.5),A,ES13.5,A,ES13.5)') &
               'SNRT_CHIMES_COLD_RECEIVER_REJECT rank=',myid,' thread=',omp_get_thread_num(), &
               ' cell=',cell,' status=',receiver_status, &
               ' controls(nH,Tgas,Tdust,dt,dx,dust_ratio,surface,unused,chat)=',controls, &
               ' charge=',charge,' max_element_delta=',maxval(abs(measured-elements/elements(1)))
       else
          write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0)')'SNRT_CHIMES_COLD_RECEIVER_REJECT rank=',myid, &
               ' thread=',omp_get_thread_num(),' cell=',cell,' status=',receiver_status,' budget_status=',diag_status
       endif
       if(controls(2)<primordial_min_temperature)then
          ! Record the rejected composition for a one-cell reproduction.
          emitted_max=0d0
          if(present(emitted_number))emitted_max(1)=maxval(abs(emitted_number))
          if(present(emitted_energy))emitted_max(2)=maxval(abs(emitted_energy))
          write(*,'(A,2(1X,I0),*(1X,ES24.16E3))') 'SNRT_CHIMES_SUBK_STATE',myid,cell, &
               aexp,normalized_solid_charge,maxval(abs(number)),maxval(abs(radiation_energy)),emitted_max, &
               controls,elements/elements(1),old/elements(1)
       endif
       ierr=receiver_status
       return
    endif
    staged=new*elements(1)
    proposed_energy=nonthermal+chimes_live_capacity(staged,sd)*t/(sd*sv**2)
    ierr=1
    if(.not.ieee_is_finite(proposed_energy).or.any(.not.ieee_is_finite(staged)))return
    state=staged;energy=proposed_energy;next_number=pn;next_energy=pe;ledger=budget
    grain_number=gn;grain_energy=ge;ierr=0
    if(present(event_info))event_info=events
    if(present(phase_energy))phase_energy=phase_e
    if(present(phase_moment))phase_moment=phase_p
  end subroutine

  subroutine chimes_live_grain_scatter(nd,number,energy,momentum,mass,directions,weights,dt,chat,work,ierr)
    integer,intent(in)::nd
    real(dp),intent(inout)::number(nd,chimes_ng),energy(nd,chimes_ng),momentum(3,4),work(4)
    real(dp),intent(in)::mass(4),directions(3,nd),weights(nd),dt,chat
    integer,intent(out)::ierr
    real(dp),allocatable::nn(:,:),ee(:,:)
    real(dp)::tau(4,chimes_ng),p(3,4),w(4),gn(nd,chimes_ng),ge(nd,chimes_ng),group_n
    integer::b,g,k,j
    real(dp),parameter::ev_erg=1.602176634d-12
    ierr=1
    if(.not.ready.or..not.snrt_chimes_transition_enabled())return
    if(nd<1.or.nd>720.or.any(.not.ieee_is_finite([mass,dt,chat])).or.any(mass<0).or.dt<0.or.chat<=0.or.chat>1)return
    p=momentum;w=0;tau=0
    ! Explicit group-grey moving closure: photon-weighted D03 transport Q
    ! from the current per-ray node reconstruction, frozen for this call.
    ! The existing nine-group moving solver conserves N and kinetic+lab E;
    ! this is not a new node-resolved or cross-group Doppler transport model.
    ! Exact zero incident N AND E: no node reconstruction is needed.
    ! Still run the receiver below to validate phase state/directions and
    ! preserve its transactional work/momentum contract. This is local
    ! scattering only, never permission to skip transport or dark chemistry.
    if(any(number/=0).or.any(energy/=0))then
    allocate(nn(nd,128*chimes_ng),ee(nd,128*chimes_ng))
    ierr=chimes_band_nodes(band_handle,nd,number,energy,nn,ee)
    if(ierr/=0)return
    do g=1,chimes_ng
       group_n=sum(number(:,g))
       if(group_n<=0)cycle
       do k=1,128
          j=k+128*(g-1)
          do b=1,4
             tau(b,g)=tau(b,g)+sum(nn(:,j))/group_n*mass(b)*d03_band_transport(k,g,b)*snrt_scatter_c*chat*dt
          enddo
       enddo
    enddo
    endif
    gn=number;ge=energy*ev_erg
    call snrt_moving_scatter_cell(gn,ge,p,mass,tau,directions,weights,snrt_scatter_c,w,ierr)
    if(ierr/=0)return
    number=gn;energy=ge/ev_erg;momentum=p;work=w
  end subroutine chimes_live_grain_scatter

  subroutine chimes_live_fe_uv_stage(cell,sd,sv,dt,td,chat,photons,state,energy,solid,ledger,ierr,staged_row)
    ! Operate on the ALREADY staged CHIMES state; never restore pre-chemistry
    ! abundances here. All arguments remain unchanged if any check fails.
    ! Here chat is cm/s, NOT the dimensionless light-speed fraction passed
    ! to chimes_live_stage's external CHIMES controls.
    integer,intent(in)::cell
    real(dp),intent(in)::sd,sv,dt,td,chat
    real(dp),intent(inout)::photons(chimes_ng),state(chimes_ns),energy,solid,ledger(8)
    integer,intent(out)::ierr
    real(dp),optional,intent(in)::staged_row(:)
    real(dp)::row(nvar_all)
    real(dp)::elements(11),after(11),q0,q1,nh,nonthermal,e,u,n(chimes_ng),s(chimes_ns),receipt(8),bins(6)
    ierr=1
    if(.not.ready.or.min(sd,sv)<=0)return
    row=uold(cell,1:nvar_all)
    if(present(staged_row))then
       if(size(staged_row)/=nvar.and.size(staged_row)/=nvar_all)return
       row(1:size(staged_row))=staged_row
    endif
    ierr=chimes_budget(state,elements,q0)
    if(ierr/=0)return
    ierr=1
    if(elements(1)<=0)return
    nh=elements(1)*sd/atomic_mh
    nonthermal=.5d0*sum(row(2:ndim+1)**2)/row(1)+magnetic_energy(row)
#if NENER>0
    nonthermal=nonthermal+sum(row(inener:inener+NENER-1))
#endif
    e=(energy-nonthermal)*sd*sv**2;u=solid;n=photons;s=state/elements(1);receipt=0
    bins=[row(idust_bins:idust_bins+3),row(idust_iron:idust_iron+1)]*sd
    call fe_uv_step(dt,chat,nh,td,bins,n,s,e,u,fe_secondary,receipt,ierr)
    if(ierr/=0)return
    s=s*elements(1)
    ierr=chimes_budget(s,after,q1)
    if(ierr/=0)return
    ierr=9
    if(any(abs(after-elements)>2d-12*max(elements,tiny(1d0))))return
    if(abs(q1-q0)>2d-12*max(sum(state),tiny(1d0)))return
    state=s;photons=n;energy=nonthermal+e/(sd*sv**2);solid=u;ledger=receipt;ierr=0
  contains
    subroutine fe_secondary(electron_ev,abundance,f,status)
      real(dp),intent(in)::electron_ev,abundance(157)
      real(dp),intent(out)::f(5)
      integer,intent(out)::status
      f=0
      status=chimes_secondary_partition(electron_ev,abundance,f)
    end subroutine
  end subroutine chimes_live_fe_uv_stage

  subroutine chimes_live_stage(cell,sd,sv,dt,length,td,area,chat,photons,state,energy,next_photons,ierr,staged_row)
    integer,intent(in)::cell
    real(dp),intent(in)::sd,sv,dt,length,td,area,chat,photons(chimes_ng)
    real(dp),intent(out)::state(chimes_ns),energy,next_photons(chimes_ng)
    integer,intent(out)::ierr
    ! Optional complete material state. Composition, grain charge, E and
    ! momenta must come from the SAME substep; never reset chemistry to uold.
    real(dp),optional,intent(in)::staged_row(:)
    real(dp)::old(chimes_ns),elements(11),controls(9),nh,cv,t,e,nonthermal,surface
    real(dp)::abundance(chimes_ns),next_abundance(chimes_ns),reactive_dust
    real(dp)::row(nvar_all)
    logical,save::failure_reported=.false.
    row=uold(cell,1:nvar_all);energy=row(ndim+2);next_photons=photons;state=0;ierr=1
    if(present(staged_row))then
       if(size(staged_row)/=nvar.and.size(staged_row)/=nvar_all)return
       if(any(.not.ieee_is_finite(staged_row)).or.staged_row(1)<=0)return
       row(1:size(staged_row))=staged_row;energy=row(ndim+2)
    endif
    call chimes_cell_state(cell,row(idust_species:idust_species+1),old,elements,ierr,staged_row=row)
    state=old
    if(ierr/=0)return
    if(dust_dynamics_enabled())then
       nonthermal=dust_phase_kinetic(row(1:nvar))
    else
       nonthermal=.5d0*sum(row(2:ndim+1)**2)/row(1)
    endif
#if NENER>0
    nonthermal=nonthermal+sum(row(inener:inener+NENER-1))
#endif
    nonthermal=nonthermal+magnetic_energy(row)
    e=(energy-nonthermal)*sd*sv**2
    cv=chimes_live_capacity(old,sd)
    if(cv<=0.or.e<=0)then
       ierr=1;return
    endif
    nh=elements(1)*sd/atomic_mh
    abundance=old/elements(1);t=e/cv
    ! Richings+2014a section 2.4, eq. 2.12 adopts 1e-21 cm^2/H
    ! for Cazaux--Tielens formation at solar dust abundance. Replace that
    ! area with the actual two-size geometric area, not the optical Q.
    ! D/D_MW = (dust/H mass)/0.01; the product D*surface = area/1e-21
    ! is independent of this bookkeeping MW mass normalization. Applying
    ! the same area scaling to grain recombination is a comparison closure.
    surface=1d0
    reactive_dust=row(idust)
    if(dust_iron_enabled().or.dust_pah_charged())reactive_dust=sum(row(idust_species:idust_species+1))
    ! The Fe comparison does NOT assign C/silicate catalytic formation or
    ! grain recombination coefficients to metallic surfaces.
    if(reactive_dust>0)surface=area/(1d-21*reactive_dust/(elements(1)*.01d0))
    controls=[nh,t,td,dt,length,reactive_dust/(elements(1)*.01d0),surface,0d0,chat]
    ierr=chimes_cell_charged(controls,elements/elements(1),abundance,cell_solid_charge(cell,row)/elements(1), &
         photons,t,next_abundance,next_photons)
    if(ierr/=0)then
!$omp critical(chimes_failure_report)
       if(.not.failure_reported)then
          write(*,*)'CHIMES rejected cell/status: ',cell,ierr
          write(*,*)'CHIMES controls [nH,Tgas,Tdust,dt,dx,D,area,CR,chat]: ',controls
          failure_reported=.true.
       endif
!$omp end critical(chimes_failure_report)
       return
    endif
    state=next_abundance*elements(1)
    energy=nonthermal+chimes_live_capacity(state,sd)*t/(sd*sv**2)
    if(.not.ieee_is_finite(energy))ierr=1
  end subroutine
end module
