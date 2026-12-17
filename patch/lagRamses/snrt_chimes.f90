! ISO C binding to the native CHIMES receiver. Integration builds opt in;
! the no-CHIMES production baseline never needs this external dependency.
module snrt_chimes
  use iso_c_binding
  use omp_lib, only: omp_get_thread_num,omp_get_wtime
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use snrt_spectral_contract, only: chimes_ng => snrt_ngroups
  use snrt_thermochemistry, only: snrt_secondary_fractions,snrt_secondary_tables_loaded, &
       snrt_secondary_energy_slice,snrt_secondary_raw_grid,snrt_secondary_nenergy,snrt_alpha_hydrogen_case_b
  implicit none
  private
  integer,parameter,public::chimes_ns=157
  integer,parameter::electron=1,neutral_h=2,ionized_h=3,neutral_he=5,ionized_he=6,doubly_ionized_he=7
  real(c_double),parameter,public::primordial_min_temperature=1d0
  real(c_double),parameter::chimes_min_temperature=10d0,subkelvin_min_temperature=.5d0
  real(c_double),parameter::helium_rate_min_temperature=3.162277660168379d0
  real(c_double),parameter::hi_cross_section_he_edge=1.239522243134448d-18
  ! For uniform emission/opacity in a cube, escaping the cell is bounded
  ! by min(1,3/(2*tau)). The 0.5--1 K Seaton ground-to-excited rate
  ! and kinetic-cooling ratios are below 0.17 at the 1 K anchor and
  ! decrease towards lower T. Allow a conservative ratio of 0.5 and
  ! bound either missing direct-ground contribution by 1% of case B.
  real(c_double),parameter::subkelvin_ground_ratio_bound=.5d0,subkelvin_case_b_error=.01d0
  real(c_double),parameter::subkelvin_min_hi_tau=1.5d0*subkelvin_ground_ratio_bound/subkelvin_case_b_error
  ! Last local split timings; thread-private, never part of the physical state.
  real(c_double),public,save::chimes_last_split_wall(2)=0
!$omp threadprivate(chimes_last_split_wall)
  ! CVODE work counters for the most recent spectral photo integration.
  integer(c_long_long),public,save::chimes_last_photo_solver(3)=0_c_long_long
!$omp threadprivate(chimes_last_photo_solver)
  public::chimes_initialize,chimes_neutral,chimes_budget,chimes_cell
  public::chimes_reconcile,chimes_locked,chimes_identity
  public::chimes_boltzmann
  public::chimes_ng
  public::chimes_set_expansion,chimes_cmb_temperature,chimes_set_dark_fast
  public::chimes_nuclear_sums
  public::chimes_group_binding
  public::chimes_secondary_partition
  public::chimes_reconcile_charged,chimes_reconcile_transported,chimes_cell_charged
  public::chimes_charge_supported
  public::chimes_band_load,chimes_band_free,chimes_band_reactions,chimes_band_moments
  public::chimes_band_photo_step
  public::chimes_band_photo_dust_step
  public::chimes_band_photo_dust_groups
  public::chimes_photo_debug_context
  public::chimes_molecular_load,chimes_molecular_free,chimes_band_photo_molecular_step
  public::chimes_molecular_factors,chimes_cell_band_cold_molecular
  public::chimes_molecular_temperature_max
  public::chimes_band_photo_molecular_groups,chimes_band_photo_molecular_emission
  public::chimes_band_nodes,chimes_band_photo_molecular_phases
  public::chimes_cell_band_hot_atomic
  public::chimes_atomize,chimes_transition_supported,chimes_cell_transition_dark
  public::chimes_primordial_boundary_supported
  public::chimes_round_subnormal_survivors
  interface
     integer(c_int) function chimes_primordial_boundary_supported() bind(C,name='snrt_chimes_primordial_boundary_supported')
       import
     end function
     integer(c_int) function chimes_cell_transition_dark_floor(controls,elements,old,unilluminated, &
          t,new,elapsed) bind(C,name='snrt_chimes_cell_transition_dark_floor')
       import
       real(c_double),intent(in)::controls(9),elements(11),old(chimes_ns)
       integer(c_int),value::unilluminated
       real(c_double),intent(out)::t,new(chimes_ns),elapsed
     end function
     integer(c_int) function chimes_set_dark_fast(enabled) bind(C,name='snrt_chimes_set_dark_fast')
       import
       integer(c_int),value::enabled
     end function
     integer(c_int) function chimes_set_expansion(a) bind(C,name='snrt_chimes_set_expansion')
       import
       real(c_double),value::a
     end function
     real(c_double) function chimes_cmb_temperature() bind(C,name='snrt_chimes_cmb_temperature')
       import
     end function
     subroutine chimes_photo_solver_stats(out) bind(C,name='snrt_chimes_photo_solver_stats')
       import c_long_long
       integer(c_long_long),intent(out)::out(3)
     end subroutine
     subroutine chimes_photo_debug_context(rank,cell,thread) bind(C,name='snrt_chimes_photo_debug_context')
       import c_int
       integer(c_int),value::rank,cell,thread
     end subroutine
     integer(c_int) function chimes_band_nodes(handle,nd,number,energy,nn,ne) bind(C,name='snrt_chimes_band_nodes')
       import
       type(c_ptr),value::handle
       integer(c_int),value::nd
       real(c_double),intent(in)::number(nd,chimes_ng),energy(nd,chimes_ng)
       real(c_double),intent(inout)::nn(nd,128,chimes_ng),ne(nd,128,chimes_ng)
     end function
     integer(c_int) function chimes_band_photo_molecular_phases(handle,mol,nd,nh,dt,chat,alpha,shield, &
          pumping,old,number,energy,new,next_number,next_energy,ledger,grain_number,grain_energy, &
          phase_alpha,directions,phase_energy,phase_moment) bind(C,name='snrt_chimes_band_photo_molecular_phases')
       import
       type(c_ptr),value::handle,mol
       integer(c_int),value::nd
       real(c_double),value::nh,dt,chat,pumping
       real(c_double),intent(in)::alpha(128,chimes_ng),shield(2),old(chimes_ns),number(nd,chimes_ng),energy(nd,chimes_ng)
       real(c_double),intent(in)::phase_alpha(128,chimes_ng,4),directions(3,nd)
       real(c_double),intent(inout)::new(chimes_ns),next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(10)
       real(c_double),intent(inout)::grain_number(chimes_ng),grain_energy(chimes_ng),phase_energy(chimes_ng,4),phase_moment(3,4)
     end function
     integer(c_int) function chimes_transition_supported() bind(C,name='snrt_chimes_transition_supported')
       import
     end function
     integer(c_int) function chimes_atomize(t,old,new,tnext,cost) bind(C,name='snrt_chimes_atomize')
       import
       real(c_double),value::t
       real(c_double),intent(in)::old(chimes_ns)
       real(c_double),intent(inout)::new(chimes_ns),tnext,cost
     end function
     integer(c_int) function chimes_cell_transition_dark(controls,elements,old,atomic,nd,number,energy,solid_charge,t,new,elapsed) &
          bind(C,name='snrt_chimes_cell_transition_dark')
       import
       real(c_double),intent(in)::controls(9),elements(11),old(chimes_ns)
       integer(c_int),value::atomic,nd
       real(c_double),intent(in)::number(nd,chimes_ng),energy(nd,chimes_ng)
       real(c_double),value::solid_charge
       real(c_double),intent(out)::t,new(chimes_ns),elapsed
     end function
     integer(c_int) function chimes_cell_transition_dark_state(controls,elements,old,atomic,unilluminated, &
          solid_charge,t,new,elapsed) bind(C,name='snrt_chimes_cell_transition_dark_state')
       import
       real(c_double),intent(in)::controls(9),elements(11),old(chimes_ns)
       integer(c_int),value::atomic,unilluminated
       real(c_double),value::solid_charge
       real(c_double),intent(out)::t,new(chimes_ns),elapsed
     end function
     integer(c_int) function chimes_band_photo_molecular_emission(handle,mol,nd,nh,dt,chat,alpha,shield, &
          pumping,old,number,energy,new,next_number,next_energy,ledger,grain_number,grain_energy, &
          emitted_number,emitted_energy,weights) bind(C,name='snrt_chimes_band_photo_molecular_emission')
       import
       type(c_ptr),value::handle,mol
       integer(c_int),value::nd
       real(c_double),value::nh,dt,chat,pumping
       real(c_double),intent(in)::alpha(128,chimes_ng),shield(2),old(chimes_ns),number(nd,chimes_ng),energy(nd,chimes_ng)
       real(c_double),intent(in)::emitted_number(chimes_ng),emitted_energy(chimes_ng),weights(nd)
       real(c_double),intent(inout)::new(chimes_ns),next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(10)
       real(c_double),intent(inout)::grain_number(chimes_ng),grain_energy(chimes_ng)
     end function
     real(c_double) function chimes_molecular_temperature_max() bind(C,name='snrt_chimes_molecular_temperature_max')
       import
     end function
     integer(c_int) function chimes_band_photo_molecular_groups(handle,mol,nd,nh,dt,chat,alpha,shield, &
          pumping,old,number,energy,new,next_number,next_energy,ledger,grain_number,grain_energy) &
          bind(C,name='snrt_chimes_band_photo_molecular_groups')
       import
       type(c_ptr),value::handle,mol
       integer(c_int),value::nd
       real(c_double),value::nh,dt,chat,pumping
       real(c_double),intent(in)::alpha(128,chimes_ng),shield(2),old(chimes_ns),number(nd,chimes_ng),energy(nd,chimes_ng)
       real(c_double),intent(inout)::new(chimes_ns),next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(10)
       real(c_double),intent(inout)::grain_number(chimes_ng),grain_energy(chimes_ng)
     end function
     integer(c_int) function chimes_cell_cold_dark(controls,elements,old,t,new) bind(C,name='snrt_chimes_cell_cold_dark')
       import
       real(c_double),intent(in)::controls(9),elements(11),old(chimes_ns)
       real(c_double),intent(out)::t,new(chimes_ns)
     end function
     integer(c_int) function chimes_molecular_factors(t,nh,length,state,factors) bind(C,name='snrt_chimes_molecular_factors')
       import
       real(c_double),value::t,nh,length
       real(c_double),intent(in)::state(chimes_ns)
       real(c_double),intent(inout)::factors(3)
     end function
     integer(c_int) function chimes_molecular_load(path,handle,identity) bind(C,name='snrt_chimes_molecular_load')
       import
       character(c_char),intent(in)::path(*)
       type(c_ptr),intent(inout)::handle
       real(c_double),intent(inout)::identity(32)
     end function
     subroutine chimes_molecular_free(handle) bind(C,name='snrt_chimes_molecular_free')
       import
       type(c_ptr),value::handle
     end subroutine
     integer(c_int) function chimes_band_photo_molecular_step(handle,mol,nd,nh,dt,chat,alpha,shield, &
          pumping,old,number,energy,new,next_number,next_energy,ledger) bind(C,name='snrt_chimes_band_photo_molecular_step')
       import
       type(c_ptr),value::handle,mol
       integer(c_int),value::nd
       real(c_double),value::nh,dt,chat,pumping
       real(c_double),intent(in)::alpha(128,chimes_ng),shield(2),old(chimes_ns),number(nd,chimes_ng),energy(nd,chimes_ng)
       real(c_double),intent(inout)::new(chimes_ns),next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(10)
     end function
     integer(c_int) function chimes_band_photo_dust_step(handle,nd,nh,dt,chat,alpha,old,number,energy,new, &
          next_number,next_energy,ledger) bind(C,name='snrt_chimes_band_photo_dust_step')
       import
       type(c_ptr),value::handle
       integer(c_int),value::nd
       real(c_double),value::nh,dt,chat
       real(c_double),intent(in)::alpha(128,chimes_ng),old(chimes_ns),number(nd,chimes_ng),energy(nd,chimes_ng)
       real(c_double),intent(inout)::new(chimes_ns),next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(10)
     end function
     integer(c_int) function chimes_band_photo_dust_groups(handle,nd,nh,dt,chat,alpha,old,number,energy,new, &
          next_number,next_energy,ledger,grain_number,grain_energy) bind(C,name='snrt_chimes_band_photo_dust_groups')
       import
       type(c_ptr),value::handle
       integer(c_int),value::nd
       real(c_double),value::nh,dt,chat
       real(c_double),intent(in)::alpha(128,chimes_ng),old(chimes_ns),number(nd,chimes_ng),energy(nd,chimes_ng)
       real(c_double),intent(inout)::new(chimes_ns),next_number(nd,chimes_ng),next_energy(nd,chimes_ng)
       real(c_double),intent(inout)::ledger(10),grain_number(chimes_ng),grain_energy(chimes_ng)
     end function
     integer(c_int) function chimes_band_photo_step(handle,nd,nh,dt,chat,old,number,energy,new, &
          next_number,next_energy,ledger) bind(C,name='snrt_chimes_band_photo_step')
       import
       type(c_ptr),value::handle
       integer(c_int),value::nd
       real(c_double),value::nh,dt,chat
       real(c_double),intent(in)::old(chimes_ns),number(nd,chimes_ng),energy(nd,chimes_ng)
       real(c_double),intent(inout)::new(chimes_ns),next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(8)
     end function
     ! Atomic spectral building block only; this does not enable the live
     ! CHIMES+N/E receiver. Load/free outside threaded cell loops.
     integer(c_int) function chimes_band_load(path,handle,nr,ns,identity) bind(C,name='snrt_chimes_band_load')
       import
       character(c_char),intent(in)::path(*)
       type(c_ptr),intent(inout)::handle
       integer(c_int),intent(inout)::nr,ns
       real(c_double),intent(inout)::identity(32)
     end function
     subroutine chimes_band_free(handle) bind(C,name='snrt_chimes_band_free')
       import
       type(c_ptr),value::handle
     end subroutine
     integer(c_int) function chimes_band_reactions(handle,nr,mapping) bind(C,name='snrt_chimes_band_reactions')
       import
       type(c_ptr),value::handle
       integer(c_int),value::nr
       integer(c_int),intent(inout)::mapping(5,nr)
     end function
     integer(c_int) function chimes_band_moments(handle,nd,nr,number,energy,moments) &
          bind(C,name='snrt_chimes_band_moments')
       import
       type(c_ptr),value::handle
       integer(c_int),value::nd,nr
       real(c_double),intent(in)::number(nd,chimes_ng),energy(nd,chimes_ng)
       ! N*sigma, N*sigma*E, N*sigma*(E-binding); not accepted photons.
       real(c_double),intent(inout)::moments(nr,3,chimes_ng)
     end function
     integer(c_int) function chimes_charge_supported() bind(C,name='snrt_chimes_charge_supported')
       import
     end function
     ! solid_charge is signed elementary charges in the SAME normalization
     ! as old (per H for cell; number density also allowed for reconcile).
     ! Frozen solid charge here is not a PAH charging evolution algorithm.
     integer(c_int) function chimes_reconcile_charged(elements,old,solid_charge,new) &
          bind(C,name='snrt_chimes_reconcile_charged')
       import
       real(c_double),intent(in)::elements(11),old(chimes_ns)
       real(c_double),value::solid_charge
       real(c_double),intent(out)::new(chimes_ns)
     end function
     integer(c_int) function chimes_reconcile_transported(elements,total_element_scale,old,solid_charge,new) &
          bind(C,name='snrt_chimes_reconcile_transported')
       import
       real(c_double),intent(in)::elements(11),total_element_scale(11),old(chimes_ns)
       real(c_double),value::solid_charge
       real(c_double),intent(out)::new(chimes_ns)
     end function
     integer(c_int) function chimes_cell_charged(controls,elements,old,solid_charge,photons,t,new,next_photons) &
          bind(C,name='snrt_chimes_cell_charged')
       import
       real(c_double),intent(in)::controls(9),elements(11),old(chimes_ns),photons(chimes_ng)
       real(c_double),value::solid_charge
       real(c_double),intent(out)::t,new(chimes_ns),next_photons(chimes_ng)
     end function
     integer(c_int) function chimes_cell_charged_unilluminated(controls,elements,old,solid_charge,photons, &
          zero_incident,t,new,next_photons) bind(C,name='snrt_chimes_cell_charged_unilluminated')
       import
       real(c_double),intent(in)::controls(9),elements(11),old(chimes_ns),photons(chimes_ng)
       real(c_double),value::solid_charge
       integer(c_int),value::zero_incident
       real(c_double),intent(out)::t,new(chimes_ns),next_photons(chimes_ng)
     end function
     integer(c_int) function chimes_secondary_partition(energy,state,fractions) &
          bind(C,name='snrt_chimes_secondary_partition')
       import
       real(c_double),value::energy
       real(c_double),intent(in)::state(chimes_ns)
       real(c_double),intent(out)::fractions(5)
     end function
     integer(c_int) function chimes_group_binding(n,edges,means) bind(C,name='snrt_chimes_group_binding')
       import
       integer(c_int),value::n
       real(c_double),intent(in)::edges(*),means(*)
     end function
     integer(c_int) function chimes_nuclear_sums(state,elements) bind(C,name='snrt_chimes_nuclear_sums')
       import
       real(c_double),intent(in)::state(chimes_ns)
       real(c_double),intent(out)::elements(11)
     end function
     real(c_double) function chimes_boltzmann() bind(C,name='snrt_chimes_boltzmann')
       import
     end function
     integer(c_int) function chimes_identity(values) bind(C,name='snrt_chimes_identity')
       import
       real(c_double),intent(out)::values(320)
     end function
     integer(c_int) function chimes_reconcile(elements,old,new) bind(C,name='snrt_chimes_reconcile')
       import
       real(c_double),intent(in)::elements(11),old(chimes_ns)
       real(c_double),intent(out)::new(chimes_ns)
     end function
     integer(c_int) function chimes_locked(abundance,elements) bind(C,name='snrt_chimes_locked')
       import
       real(c_double),intent(in)::abundance(chimes_ns)
       real(c_double),intent(out)::elements(11)
     end function
     integer(c_int) function chimes_initialize(path,n,paths,stride) bind(C,name='snrt_chimes_initialize')
       import
       character(c_char),intent(in)::path(*),paths(*)
       integer(c_int),value::n,stride
     end function
     integer(c_int) function chimes_neutral(elements,abundance) bind(C,name='snrt_chimes_neutral')
       import
       real(c_double),intent(in)::elements(11)
       real(c_double),intent(out)::abundance(chimes_ns)
     end function
     integer(c_int) function chimes_budget(abundance,elements,charge) bind(C,name='snrt_chimes_budget')
       import
       real(c_double),intent(in)::abundance(chimes_ns)
       real(c_double),intent(out)::elements(11),charge
     end function
     integer(c_int) function chimes_cell(controls,elements,old,photons,t,new,next_photons) bind(C,name='snrt_chimes_cell')
       import
       real(c_double),intent(in)::controls(9),elements(11),old(chimes_ns),photons(chimes_ng)
       real(c_double),intent(out)::t,new(chimes_ns),next_photons(chimes_ng)
     end function
  end interface
contains
  integer function chimes_round_subnormal_survivors(scale,incoming_energy,number,energy) result(status)
    ! FP32 storage of photon N cannot retain subnormal survivors with an
    ! independent FP64 energy. Round ONLY this storage tail as a paired N/E
    ! packet, preserving its mean energy. Bound the absolute energy change
    ! to FP64 roundoff of this cell's incoming radiation, not a physical floor.
    real(c_double),intent(in)::scale,incoming_energy
    real(c_double),intent(inout)::number(:,:),energy(:,:)
    real(c_double)::n(size(number,1),size(number,2)),e(size(number,1),size(number,2)),q,change
    integer::i,g
    status=1
    if(any(shape(number)/=shape(energy)).or..not.ieee_is_finite(scale).or.scale<=0)return
    if(.not.ieee_is_finite(incoming_energy).or.incoming_energy<0)return
    if(any(.not.ieee_is_finite(number)).or.any(.not.ieee_is_finite(energy)))return
    if(any(number<0).or.any(energy<0).or.any((number==0).neqv.(energy==0)))return
    n=number;e=energy;change=0
    do g=1,size(n,2)
       do i=1,size(n,1)
          if(n(i,g)<=0.or.n(i,g)/scale>=real(tiny(0.0_c_float),c_double))cycle
          q=real(real(n(i,g)/scale,c_float),c_double)*scale
          e(i,g)=e(i,g)*(q/n(i,g));n(i,g)=q
          change=change+abs(e(i,g)-energy(i,g))
       enddo
    enddo
    if(change>64*epsilon(1d0)*incoming_energy)return
    number=n;energy=e;status=0
  end function

  integer function chimes_cell_band_cold_molecular(handle,mol,nd,controls,elements,old,alpha,number,energy, &
       temperature,new,next_number,next_energy,ledger,grain_number,grain_energy,transition,event_info, &
       phase_alpha,directions,phase_energy,phase_moment,debug_cell,debug_rank,solid_charge, &
       emitted_number,emitted_energy,emission_weights,dark_interval_trial,primordial_igm,primordial_helium, &
       primordial_subkelvin) result(status)
    ! Cold split, optionally extended by the explicit energy-aware transition.
    ! Molecular carriers convert only through the budgeted atomization helper;
    ! this is NOT permission to extrapolate molecular rates or raise Tmol_K.
    ! Shielding/pump factors are frozen at entry (first-order coefficient split).
    type(c_ptr),intent(in)::handle,mol
    integer,intent(in)::nd
    real(c_double),intent(in)::controls(9),elements(11),old(chimes_ns),alpha(128,chimes_ng),number(nd,chimes_ng),energy(nd,chimes_ng)
    real(c_double),intent(inout)::temperature,new(chimes_ns),next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(11)
    real(c_double),optional,intent(inout)::grain_number(chimes_ng),grain_energy(chimes_ng)
    logical,optional,intent(in)::transition,dark_interval_trial,primordial_igm,primordial_helium,primordial_subkelvin
    real(c_double),optional,intent(inout)::event_info(2) ! event count, cost eV/cm3
    real(c_double),optional,intent(in)::phase_alpha(128,chimes_ng,4),directions(3,nd)
    real(c_double),optional,intent(inout)::phase_energy(chimes_ng,4),phase_moment(3,4)
    integer,optional,intent(in)::debug_cell
    integer,optional,intent(in)::debug_rank
    real(c_double),optional,intent(in)::solid_charge
    real(c_double),optional,intent(in)::emitted_number(chimes_ng),emitted_energy(chimes_ng),emission_weights(nd)
    real(c_double)::phase_e(chimes_ng,4),phase_p(3,4)
    real(c_double)::photo(chimes_ns),chem(chimes_ns),pn(nd,chimes_ng),pe(nd,chimes_ng),budget(11),ctl(9),factors(3)
    real(c_double)::measured(11),charge,temp,solid_q,gn(chimes_ng),ge(chimes_ng),post_photo,tmin,tmax
    real(c_double)::incoming(chimes_ns),projected(chimes_ns),tin,elapsed,root_time,cost,entry_cost,events(2)
    logical::local_helium
    logical::general,atomic_remainder,zero_incident,local_emission,long_dark,allow_primordial
    integer::photo_debug_rank,photo_debug_cell
    real(c_double)::split_start
    real(c_double),parameter::ev_erg=1.602176634d-12
    status=2
    chimes_last_split_wall=0
    chimes_last_photo_solver=0_c_long_long
    if(present(phase_alpha).neqv.present(directions))return
    if(present(phase_alpha).neqv.present(phase_energy))return
    if(present(phase_alpha).neqv.present(phase_moment))return
    local_emission=present(emitted_number)
    if((local_emission.neqv.present(emitted_energy)).or.(local_emission.neqv.present(emission_weights)))return
    if(local_emission.and.present(phase_alpha))return
    tmax=chimes_molecular_temperature_max()
    general=.false.;if(present(transition))general=transition
    if(general.and.chimes_transition_supported()/=1)return
    if(nd<1.or.nd>720.or..not.c_associated(handle).or..not.c_associated(mol))return
    if(any(.not.ieee_is_finite(controls)).or.any(controls<0).or.controls(1)<=0)return
    if(controls(2)<subkelvin_min_temperature.or.controls(2)>merge(1d9,tmax,general).or. &
         controls(3)<1.or.controls(3)>1d4)return
    if(controls(9)<=0.or.controls(9)>1.or.any(.not.ieee_is_finite(elements)).or.any(elements<0))return
    zero_incident=all(ieee_is_finite(number)).and.all(ieee_is_finite(energy))
    if(zero_incident)zero_incident=all(number==0d0).and.all(energy==0d0)
    if(local_emission)zero_incident=zero_incident.and.all(emitted_number==0d0).and.all(emitted_energy==0d0)
    long_dark=.false.
    if(present(dark_interval_trial))long_dark=dark_interval_trial
    if(long_dark)then
       ! With neither incident nor emitted photons there is no light-crossing
       ! limit. A change of chemical network still needs the reference cadence.
       if(.not.general.or..not.zero_incident.or.controls(6)/=0d0.or.present(phase_alpha))return
       if(controls(2)>=tmax)then
          status=51
          return
       endif
    else if(.not.zero_incident)then
       ! Only the photon update has a light-crossing bound. A dark cell
       ! still integrates the material network over the requested interval.
       if(2.99792458d10*controls(9)*controls(4)>controls(5)*(1+1d-12))return
    endif
    solid_q=0d0
    if(present(solid_charge))solid_q=solid_charge
    if(.not.ieee_is_finite(solid_q))return
    status=chimes_budget(old,measured,charge)
    if(status/=0)return
    status=2
    if(any(abs(measured-elements)>1d-8*max(elements,1d-20)).or.abs(charge+solid_q)>1d-10)return
    local_helium=.false.
    if(present(primordial_helium))local_helium=primordial_helium
    allow_primordial=.false.
    if(present(primordial_igm))then
       ! The photo stage still uses the actual dust opacity. Restrict the
       ! omission of collisional grain terms to trace dust mass and area.
       allow_primordial=primordial_igm.and.general.and..not.present(phase_alpha).and.solid_q==0d0.and. &
            max(controls(6),controls(6)*controls(7))<=1d-8.and.controls(8)==0d0.and. &
            controls(1)<=.03d0.and.sum(elements(3:))<=1d-8
    endif
    tmin=primordial_min_temperature
    if(present(primordial_subkelvin))then
       ! Below 1 K use only the dark, dust-free H case-B path. The ground
       ! recombination continuum must satisfy the local case-B error bound.
       if(primordial_subkelvin.and.allow_primordial.and..not.local_helium.and.zero_incident.and.controls(6)==0d0)then
          if(controls(1)*controls(5)*old(neutral_h)*6.30d-18>=subkelvin_min_hi_tau) &
               tmin=subkelvin_min_temperature
       endif
    endif
    if(controls(2)<tmin)return
    if(controls(2)<chimes_min_temperature)then
       status=52
       if(.not.allow_primordial.or. &
            .not.primordial_composition(old,controls(2),controls(1),controls(5),local_helium))return
       ! Unshielded photo-only chemistry is sufficient only for optically
       ! negligible molecular columns. Preserve the incoming trace species.
       if(.not.zero_incident.and.controls(1)*controls(5)*sum(old(138:157))>1d12)return
    endif
    incoming=old;tin=controls(2);entry_cost=0;events=0;atomic_remainder=.false.
    if(general.and.tin>=tmax.and.controls(4)>0)then
       status=chimes_atomize(tin,incoming,projected,temp,cost)
       if(status/=0)return
       events=[merge(1d0,0d0,any(incoming(138:157)>0)),cost*controls(1)]
       incoming=projected;tin=temp;entry_cost=cost*controls(1);atomic_remainder=.true.
    endif
    if(atomic_remainder.or.(general.and.tin>=tmax).or.zero_incident.or.tin<chimes_min_temperature)then
       ! Shielding/pumping factors affect only photo-rates. Keep the native
       ! photo adapter call below so it still validates the zero field and
       ! returns its exact identity transaction; dark chemistry still runs.
       factors=[1d0,1d0,0d0];status=0
    else
       status=chimes_molecular_factors(tin,controls(1),controls(5),incoming,factors)
    endif
    if(status/=0)then
       write(*,*)'CHIMES cold-stage rejection at molecular shielding status=',status
       return
    endif
    split_start=omp_get_wtime()
    photo_debug_rank=-1;photo_debug_cell=-1
    if(present(debug_rank))photo_debug_rank=debug_rank
    if(present(debug_cell))photo_debug_cell=debug_cell
    call chimes_photo_debug_context(int(photo_debug_rank,c_int),int(photo_debug_cell,c_int), &
         int(omp_get_thread_num(),c_int))
    if(local_emission)then
       status=chimes_band_photo_molecular_emission(handle,mol,nd,controls(1),controls(4),2.99792458d10*controls(9), &
            alpha,factors(1:2),factors(3),incoming,number,energy,photo,pn,pe,budget(1:10),gn,ge, &
            emitted_number,emitted_energy,emission_weights)
    else if(present(phase_alpha))then
       status=chimes_band_photo_molecular_phases(handle,mol,nd,controls(1),controls(4),2.99792458d10*controls(9), &
            alpha,factors(1:2),factors(3),incoming,number,energy,photo,pn,pe,budget(1:10),gn,ge, &
            phase_alpha,directions,phase_e,phase_p)
    else
       status=chimes_band_photo_molecular_groups(handle,mol,nd,controls(1),controls(4),2.99792458d10*controls(9), &
            alpha,factors(1:2),factors(3),incoming,number,energy,photo,pn,pe,budget(1:10),gn,ge)
    endif
    call chimes_photo_debug_context(-1_c_int,-1_c_int,-1_c_int)
    call chimes_photo_solver_stats(chimes_last_photo_solver)
    if(status/=0)then
       write(*,*)'CHIMES cold-stage rejection at spectral photo receiver status=',status
       return
    endif
    chimes_last_split_wall(1)=omp_get_wtime()-split_start
    if(controls(4)==0)then
       temperature=controls(2);new=old;next_number=number;next_energy=energy;ledger=0
       if(present(grain_number))grain_number=0
       if(present(grain_energy))grain_energy=0
       if(present(event_info))event_info=0
       if(present(phase_energy))phase_energy=0
       if(present(phase_moment))phase_moment=0
       return
    endif
    status=8
    if(sum(photo)<=0)return
    ctl=controls
    ctl(2)=(tin*sum(incoming)+budget(1)*ev_erg/(1.5d0*chimes_boltzmann()*controls(1)))/sum(photo)
    if(tin<primordial_min_temperature.and.zero_incident)ctl(2)=tin
    if(.not.ieee_is_finite(ctl(2)).or.ctl(2)<tmin.or.ctl(2)>merge(1d9,tmax,general))return
    post_photo=1.5d0*chimes_boltzmann()*controls(1)*sum(photo)*ctl(2)
    split_start=omp_get_wtime()
    if(ctl(2)<chimes_min_temperature)then
       status=52
       if(.not.allow_primordial.or..not.primordial_composition(photo,ctl(2),ctl(1),ctl(5),local_helium))return
       call primordial_dark_advance(ctl(1),ctl(5),ctl(2),ctl(4),photo,local_helium,tmin,projected,temp,elapsed,status)
       if(status/=0)return
       ! A dark crossing restarts the existing solver only for the remaining
       ! time. The entry photo transaction has already been applied once.
       ctl(2)=temp
       ctl(4)=ctl(4)-elapsed
       photo=projected
       chem=projected
    endif
    if(ctl(4)>0d0)then
       if(general)then
          if(ctl(2)>=tmax)then
             if(long_dark)then
                status=51
                return
             endif
             status=chimes_atomize(ctl(2),photo,projected,temp,cost)
             if(status/=0)return
             events=events+[merge(1d0,0d0,any(photo(138:157)>0)),cost*controls(1)]
             photo=projected;ctl(2)=temp;atomic_remainder=.true.
          endif
          if(allow_primordial.and..not.atomic_remainder.and.primordial_composition(photo,ctl(2),ctl(1),ctl(5),local_helium).and. &
               chimes_primordial_boundary_supported()==1)then
             status=chimes_cell_transition_dark_floor(ctl,elements,photo,merge(1_c_int,0_c_int,zero_incident), &
                  temp,chem,elapsed)
          else
             status=chimes_cell_transition_dark_state(ctl,elements,photo,merge(1,0,atomic_remainder), &
                  merge(1,0,zero_incident),solid_q,temp,chem,elapsed)
          endif
          if(status==53)then
             if(long_dark)return
             status=52
             if(.not.primordial_composition(chem,temp,ctl(1),ctl(5),local_helium).or..not.ieee_is_finite(elapsed).or. &
                  elapsed<0d0.or.elapsed>ctl(4))return
             ! Continue from the returned energy and reconciled abundances.
             ! A conflicting slope at the two boundaries must not loop or
             ! create artificial heat by pinning the gas at the boundary.
             ctl(4)=ctl(4)-elapsed
             tin=temp
             call primordial_dark_advance(ctl(1),ctl(5),tin,ctl(4),chem,local_helium,tmin,projected,temp,elapsed,status)
             if(status/=0)return
             if(elapsed/=ctl(4))then
                status=52
                return
             endif
             chem=projected
          else if(status==51)then
             if(long_dark)return
             ! A CVODE root, not a failed Newton trial or bisection on status50.
             status=8
             if(abs(temp-tmax)>1d-7*tmax.or.elapsed<0.or.elapsed>ctl(4))return
             root_time=elapsed
             status=chimes_atomize(temp,chem,projected,tin,cost)
             if(status/=0)return
             events=events+[merge(1d0,0d0,any(chem(138:157)>0)),cost*controls(1)]
             ctl(2)=tin;ctl(4)=max(0d0,ctl(4)-root_time)
             status=chimes_cell_transition_dark_state(ctl,elements,projected,1,merge(1,0,zero_incident), &
                  solid_q,temp,chem,elapsed)
          endif
       else
          status=chimes_cell_cold_dark(ctl,elements,photo,temp,chem)
       endif
    endif
    if(status/=0)then
       write(*,*)'CHIMES cold-stage rejection at dark chemistry status=',status, &
            ' transition=',general,' T=',ctl(2),' dt=',ctl(4)
       return
    endif
    status=8
    chimes_last_split_wall(2)=omp_get_wtime()-split_start
    if(temp<merge(tmin,chimes_min_temperature,allow_primordial).or. &
         temp>merge(1d9,tmax,general))return
    budget(11)=(1.5d0*chimes_boltzmann()*controls(1)*sum(chem)*temp-post_photo)/ev_erg-entry_cost
    if(.not.ieee_is_finite(budget(11)))return
    temperature=temp;new=chem;next_number=pn;next_energy=pe;ledger=budget;status=0
    if(present(grain_number))grain_number=gn
    if(present(grain_energy))grain_energy=ge
    if(present(event_info))event_info=events
    if(present(phase_energy))phase_energy=phase_e
    if(present(phase_moment))phase_moment=phase_p
  end function

  pure logical function primordial_helium_ots(state,temperature,nh,dx,enabled) result(eligible)
    real(c_double),intent(in)::state(chimes_ns),temperature,nh,dx
    logical,intent(in)::enabled
    ! Use the local limit only when the HI mean free path at the He I
    ! edge is at most 1% of a cell. The optically thin case needs transport.
    eligible=enabled.and.temperature>=helium_rate_min_temperature.and. &
         nh*dx*state(neutral_h)*hi_cross_section_he_edge>=100d0
  end function

  pure logical function primordial_composition(state,temperature,nh,dx,local_helium)
    real(c_double),intent(in)::state(chimes_ns),temperature,nh,dx
    logical,intent(in)::local_helium
    logical::helium_allowed
    helium_allowed=state(ionized_he)+state(doubly_ionized_he)<=1d-8
    if(primordial_helium_ots(state,temperature,nh,dx,local_helium))then
       ! Trace He II only. Keep He III within the original trace limit.
       helium_allowed=state(ionized_he)<=1d-5.and.state(doubly_ionized_he)<=1d-8
    endif
    primordial_composition=state(ionized_h)<=.02d0.and.helium_allowed.and.sum(state(138:157))<=1d-4
  end function

  pure subroutine primordial_helium_rates(temperature,h0,he0,rate,ionizations,energy_per_recombination)
    real(c_double),intent(in)::temperature,h0,he0
    real(c_double),intent(out)::rate,ionizations,energy_per_recombination
    real(c_double),parameter::ev=1.602176634d-12,kb_ev=8.617333262145d-5
    real(c_double),parameter::he_edge=24.5874d0,h_edge=13.5984d0,cascade_ev=20.5d0
    real(c_double)::u,v,total,ground,excited,h_ground,k_total,ground_heat,excited_heat
    ! Verner & Ferland (1996), He I fit a and ground-state table.
    u=sqrt(temperature/15.54d0);v=sqrt(temperature/3.676d7)
    total=3.294d-11/(u*(1d0+u)**.309d0*(1d0+v)**1.691d0)
    ground=4.83d-12*sqrt(10d0/temperature)
    excited=total-ground
    ! Glover & Savin (2009) eqs. 9-10. The ground-state continuum can
    ! ionize HI or HeI. The excited-state yield uses the low-density limit.
    h_ground=ground*h0*hi_cross_section_he_edge/(h0*hi_cross_section_he_edge+he0*7.43d-18)
    rate=excited+h_ground
    ionizations=(h_ground+.96d0*excited)/rate
    ! Capture-weighted electron kinetic energy comes from the derivative of
    ! the Maxwellian rate. A ground photon recycled on He returns that
    ! electron's kinetic energy. Excited cascades use an effective 20.5 eV
    ! ionizing photon between the low-lying singlet and triplet line energies.
    k_total=kb_ev*temperature*(1d0-.1545d0*u/(1d0+u)-.8455d0*v/(1d0+v))
    ground_heat=h_ground*(he_edge-h_edge+kb_ev*temperature)+(ground-h_ground)*kb_ev*temperature
    excited_heat=.96d0*excited*(cascade_ev-h_edge)
    energy_per_recombination=ev*(ground_heat+excited_heat-total*k_total)/rate
  end subroutine

  subroutine primordial_hydrogen_recombination(temp,alpha,cooling)
    real(c_double),intent(in)::temp
    real(c_double),intent(out)::alpha,cooling
    real(c_double),parameter::rydberg_kelvin=157807d0,ground_limit=.7973d0
    real(c_double)::reference_t,lambda,lambda_seaton,rate_ratio,kinetic_ratio

    ! Hui & Gnedin (1997), Appendix A, case B coefficients on [1, 1e9] K.
    reference_t=max(temp,primordial_min_temperature)
    lambda=315614d0/reference_t
    alpha=snrt_alpha_hydrogen_case_b(reference_t)
    cooling=(3.435d-30*reference_t*lambda**1.970d0/(1d0+(lambda/2.250d0)**.376d0)**3.720d0)/alpha
    if(temp>=primordial_min_temperature)return

    ! Seaton (1959), eqs. 36 and 52. Subtract the ground-state terms
    ! in their common threshold limit (table VI and Maxwellian moment).
    ! Anchor both case-B coefficients to the existing 1 K model.
    lambda_seaton=rydberg_kelvin/temp
    rate_ratio=seaton_shape(lambda_seaton,.4288d0,.469d0)/seaton_shape(rydberg_kelvin,.4288d0,.469d0)
    kinetic_ratio=seaton_shape(lambda_seaton,-.0713d0,.640d0)/seaton_shape(rydberg_kelvin,-.0713d0,.640d0)
    alpha=alpha*rate_ratio/sqrt(temp)
    cooling=cooling*temp*kinetic_ratio/rate_ratio
  contains
    pure real(c_double) function seaton_shape(lambda,offset,correction) result(shape)
      real(c_double),intent(in)::lambda,offset,correction
      shape=offset+.5d0*log(lambda)+correction*lambda**(-1d0/3d0)-ground_limit
    end function
  end subroutine

  subroutine primordial_dark_advance(nh,dx,tin,dt,old,local_helium,tmin,next,temp,elapsed,status)
    real(c_double),intent(in)::nh,dx,tin,dt,old(chimes_ns),tmin
    logical,intent(in)::local_helium
    real(c_double),intent(out)::next(chimes_ns),temp,elapsed
    integer,intent(out)::status
    real(c_double)::cmb,heat_capacity,particles,xh,xe,rate,cooling,compton,remaining,step
    real(c_double)::tt,loss,tr_lo,tr_hi,tr_mid,alpha,energy_rate
    real(c_double)::he_rate,he_yield,he_heat,he_loss,net_electron_loss
    real(c_double),parameter::relative_substep=.02d0
    integer::it
    logical::crossed
    next=old;temp=tin;elapsed=0
    status=52
    cmb=chimes_cmb_temperature()
    if(.not.ieee_is_finite(cmb).or.cmb<=0)return
    heat_capacity=1.5d0*chimes_boltzmann()
    particles=sum(old)
    remaining=dt
    crossed=.false.
    do while(remaining>0d0)
       xh=next(ionized_h);xe=next(electron)
       if(xe==0d0)exit
       call primordial_hydrogen_recombination(temp,alpha,cooling)
       rate=nh*alpha
       ! Same Compton coefficient as the CHIMES cooling operator, in
       ! erg/s/K per electron. Hydro supplies expansion/compression work.
       compton=1.017d-37*cmb**4
       energy_rate=compton*xe*abs(cmb-temp)+rate*xh*xe*(cooling+heat_capacity*temp)
       he_rate=0d0;he_yield=0d0;he_heat=0d0
       if(next(ionized_he)>0d0.and.primordial_helium_ots(next,temp,nh,dx,local_helium))then
          call primordial_helium_rates(temp,next(neutral_h),next(neutral_he),he_rate,he_yield,he_heat)
          he_rate=he_rate*nh*xe
          energy_rate=energy_rate+he_rate*next(ionized_he)*(abs(he_heat)+heat_capacity*temp*(1d0-he_yield))
       endif
       step=remaining
       if(he_rate>0d0)step=min(step,relative_substep/he_rate)
       if(energy_rate>0)step=min(step,relative_substep*heat_capacity*particles*temp/energy_rate)
       if(rate*max(xe,xh)>0)step=min(step,relative_substep/(rate*max(xe,xh)))
       if(step<=0d0.or.remaining-step>=remaining)return
       call dark_trial(step,tt,loss,he_loss)
       if(.not.ieee_is_finite(tt).or.tt<tmin)return
       crossed=tt>=chimes_min_temperature.and.tt>temp
       if(crossed)then
          if(temp>=chimes_min_temperature)exit
          ! Solve for the first passage in the current frozen-coefficient
          ! interval. The next operator takes over at the shared endpoint.
          tr_lo=0d0;tr_hi=step
          do it=1,48
             tr_mid=.5d0*(tr_lo+tr_hi)
             call dark_trial(tr_mid,tt,loss,he_loss)
             if(tt<chimes_min_temperature)then
                tr_lo=tr_mid
             else
                tr_hi=tr_mid
             endif
          enddo
          step=tr_hi
          call dark_trial(step,tt,loss,he_loss)
          tt=chimes_min_temperature
       endif
       net_electron_loss=loss+he_loss*(1d0-he_yield)
       next(electron)=xe-net_electron_loss
       next(ionized_h)=xh-loss+he_loss*he_yield
       next(neutral_h)=next(neutral_h)+loss-he_loss*he_yield
       next(ionized_he)=next(ionized_he)-he_loss
       next(neutral_he)=next(neutral_he)+he_loss
       particles=particles-net_electron_loss
       if(.not.primordial_composition(next,tt,nh,dx,local_helium))return
       temp=tt
       remaining=remaining-step
       if(crossed)exit
    enddo
    if(.not.crossed)remaining=0d0
    elapsed=dt-remaining
    status=0
  contains
    subroutine dark_trial(interval,out_t,recombined,he_recombined)
      real(c_double),intent(in)::interval
      real(c_double),intent(out)::out_t,recombined,he_recombined
      real(c_double)::a,denom,weighted_compton,electrons_removed
      a=rate*interval
      ! Positive backward-Euler root for the number of removed electron/H II
      ! pairs. Rationalization avoids subtracting nearly equal roots.
      denom=1d0+a*(xh+xe)+sqrt(1d0+2d0*a*(xh+xe)+(a*(xh-xe))**2)
      recombined=2d0*a*xh*xe/denom
      he_recombined=next(ionized_he)*(he_rate*interval)/(1d0+he_rate*interval)
      electrons_removed=recombined+he_recombined*(1d0-he_yield)
      weighted_compton=interval*compton*(xe-.5d0*electrons_removed)
      out_t=(heat_capacity*particles*temp-cooling*recombined+he_recombined*he_heat+weighted_compton*cmb)/ &
           (heat_capacity*(particles-electrons_removed)+weighted_compton)
    end subroutine
  end subroutine

  integer function chimes_cell_band_hot_atomic(handle,nd,controls,elements,old,solid_q,number,energy, &
       temperature,new,next_number,next_energy,ledger,dust_alpha,grain_number,grain_energy) result(status)
    ! First-order photo -> nonradiative chemistry split on the existing
    ! CHIMES hot atomic network. NOT a live cold/molecular/dust receiver.
    ! ledger(9) is signed dark-step gas thermal change, not escaped radiation.
    type(c_ptr),intent(in)::handle
    integer,intent(in)::nd
    real(c_double),intent(in)::controls(9),elements(11),old(chimes_ns),solid_q,number(nd,chimes_ng),energy(nd,chimes_ng)
    real(c_double),intent(inout)::temperature,new(chimes_ns),next_number(nd,chimes_ng),next_energy(nd,chimes_ng),ledger(9)
    real(c_double),optional,intent(in)::dust_alpha(128,chimes_ng)
    real(c_double),optional,intent(out)::grain_number(chimes_ng),grain_energy(chimes_ng)
    real(c_double)::photo(chimes_ns),chem(chimes_ns),pn(nd,chimes_ng),pe(nd,chimes_ng),budget(9),ctl(9)
    real(c_double)::photo_budget(10),dust_n(chimes_ng),dust_e(chimes_ng)
    real(c_double)::measured(11),charge,zero_photons(chimes_ng),dark_photons(chimes_ng),before,after,temp,post_photo_energy
    integer(c_int)::zero_incident
    real(c_double),parameter::ev_erg=1.602176634d-12,tmol=1d5
    status=2
    if(nd<1.or.nd>720.or..not.c_associated(handle))return
    if((present(dust_alpha).neqv.present(grain_number)).or. &
         (present(dust_alpha).neqv.present(grain_energy)))return
    if(any(.not.ieee_is_finite(controls)).or.any(controls<0).or.controls(1)<=0)return
    if(.not.ieee_is_finite(solid_q).or.any(.not.ieee_is_finite(elements)))return
    if(any(elements<0).or.controls(3)<1.or.controls(3)>1d4.or.controls(9)<=0.or.controls(9)>1)return
    ! The upstream hot network removes all molecular states (not H-/C-/O-).
    ! Never silently discard those carriers between the two operators.
    if(controls(2)<=tmol.or.controls(2)>1d9.or.controls(6)/=0.or.solid_q/=0)return
    if(any(old(138:157)/=0))return
    status=chimes_budget(old,measured,charge)
    if(status/=0)return
    status=2
    if(any(abs(measured-elements)>1d-8*max(elements,1d-20)).or.abs(charge)>1d-10)return
    if(present(dust_alpha))then
       status=chimes_band_photo_dust_groups(handle,nd,controls(1),controls(4),2.99792458d10*controls(9), &
            dust_alpha,old,number,energy,photo,pn,pe,photo_budget,dust_n,dust_e)
       budget(1:8)=photo_budget(1:8)
    else
       status=chimes_band_photo_step(handle,nd,controls(1),controls(4),2.99792458d10*controls(9), &
            old,number,energy,photo,pn,pe,budget(1:8))
    endif
    if(status/=0)return
    if(controls(4)==0)then
       temperature=controls(2);new=old;next_number=number;next_energy=energy;ledger=0
       if(present(dust_alpha))then
          grain_number=0;grain_energy=0
       endif
       return
    endif
    before=sum(old);after=sum(photo)
    status=8
    if(after<=0)return
    ctl=controls
    ctl(2)=(controls(2)*before+budget(1)*ev_erg/(1.5d0*chimes_boltzmann()*controls(1)))/after
    if(.not.ieee_is_finite(ctl(2)).or.ctl(2)<=tmol.or.ctl(2)>1d9)return
    if(any(photo(138:157)/=0))return
    post_photo_energy=1.5d0*chimes_boltzmann()*controls(1)*after*ctl(2)
    zero_photons=0
    ! The second operator is dark by construction; carry the original N/E
    ! state separately so roundoff repair cannot mistake it for no incident light.
    zero_incident=0_c_int
    if(all(ieee_is_finite(number)).and.all(ieee_is_finite(energy)))then
       if(all(number==0).and.all(energy==0))zero_incident=1_c_int
    endif
    status=chimes_cell_charged_unilluminated(ctl,elements,photo,solid_q,zero_photons, &
         zero_incident,temp,chem,dark_photons)
    if(status/=0)return
    status=8
    if(temp<=tmol.or.any(chem(138:157)/=0).or.any(dark_photons/=0))return
    budget(9)=(1.5d0*chimes_boltzmann()*controls(1)*sum(chem)*temp-post_photo_energy)/ev_erg
    if(.not.ieee_is_finite(budget(9)))return
    temperature=temp;new=chem;next_number=pn;next_energy=pe;ledger=budget;status=0
    if(present(dust_alpha))then
       grain_number=dust_n;grain_energy=dust_e
    endif
  end function

  integer(c_int) function fs_grid(n,energies,xi,values) bind(C,name='snrt_chimes_fs_grid')
    integer(c_int),value::n
    real(c_double),intent(out)::energies(n),xi(14),values(6,14,n)
    integer::status
    fs_grid=1
    if(n/=snrt_secondary_nenergy)return
    call snrt_secondary_raw_grid(energies,xi,values,status)
    fs_grid=status
  end function
  integer(c_int) function fs_samples(energy,values,xi) bind(C,name='snrt_chimes_fs_samples')
    real(c_double),value::energy
    real(c_double),intent(out)::values(6,14),xi(14)
    integer::status
    call snrt_secondary_energy_slice(energy,values,xi,status)
    fs_samples=status
  end function
  integer(c_int) function fs_ready() bind(C,name='snrt_chimes_fs_ready')
    fs_ready=merge(1,0,snrt_secondary_tables_loaded)
  end function
  integer(c_int) function fs_fractions(energy,xi,fractions) bind(C,name='snrt_chimes_fs_fractions')
    real(c_double),value::energy,xi
    real(c_double),intent(out)::fractions(5)
    integer::status
    call snrt_secondary_fractions(energy,xi,fractions(1),fractions(2), &
         fractions(3),fractions(4),fractions(5),status)
    fs_fractions=status
  end function
end module
