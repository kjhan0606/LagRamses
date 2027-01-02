!###########################################################################
! backup_hdf5.f90 — HDF5 parallel output for cuRAMSES
!
! dump_all_hdf5(filedir) creates a single HDF5 file per output:
!   output_NNNNN/data_NNNNN.h5
!###########################################################################
#ifdef HDF5
subroutine dump_all_hdf5(filedir, nchar)
#ifdef SNRT
  use snrt_hdf5, only: snrt_hdf5_write
#endif
  use amr_commons
  use pm_commons
  use hydro_commons
  use ramses_hdf5_io
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  character(len=*), intent(in) :: filedir
  character(len=5), intent(in) :: nchar
  character(len=200) :: h5filename
  integer :: info

  h5filename = trim(filedir)//'data_'//trim(nchar)//'.h5'

  if(myid==1) write(*,*) 'HDF5 output: ', trim(h5filename)

  ! Create file with parallel access
  call hdf5_create_parallel(h5filename, MPI_COMM_WORLD)

  ! Write sections
  call backup_header_hdf5()
  call backup_amr_hdf5()
  if(hydro) call backup_hydro_hdf5()
#ifdef SNRT
  if(hydro) call snrt_hdf5_write()
#endif
  if(poisson) call backup_poisson_hdf5()
  if(pic) call backup_part_hdf5()
  if(sink) call backup_sink_hdf5()

  call hdf5_close_file()

#ifndef WITHOUTMPI
  call MPI_BARRIER(MPI_COMM_WORLD, info)
#endif
  if(myid==1) write(*,*) 'HDF5 output done.'

end subroutine dump_all_hdf5

!###########################################################################
! Header: simulation parameters as attributes
!###########################################################################
subroutine stellar_feedback_hdf5_identity(grp,writing)
  use amr_commons
  use ramses_hdf5_io
  use stellar_enrichment_config, only: user_source_model_requested
  use stellar_ramses_runtime, only: phase0_source_identity
  implicit none
  include 'mpif.h'
  integer(HID_T),intent(in)::grp
  logical,intent(in)::writing
  real(dp),allocatable::values(:),saved(:)
  logical::exists
  integer::enabled,stored,status,nlocal
  enabled=merge(1,0,user_source_model_requested())
  if(writing)then
     call hdf5_write_attr_int(grp,'stellar_source_model_enabled',enabled)
  else
     call h5aexists_f(grp,'stellar_source_model_enabled',exists,status)
     call require_ok(status)
     stored=0
     if(exists)then
        call hdf5_read_attr_int_checked(grp,'stellar_source_model_enabled',stored,status)
        call require_ok(status)
     endif
     ! No silent activation, deactivation or legacy migration on restart.
     call require_ok(merge(0,1,enabled==stored))
  endif
  if(enabled==0)return
  call phase0_source_identity(values,status,reading_checkpoint=.not.writing)
  call require_ok(status)
  if(writing)then
     nlocal=0
     if(myid==1)nlocal=size(values)
     call hdf5_write_dataset_1d_dp(grp,'stellar_source_model_values',values,nlocal,0_i8b,int(size(values),i8b))
  else
     allocate(saved(size(values)))
     call hdf5_read_dataset_1d_dp_checked(grp,'stellar_source_model_values',saved,size(saved), &
          0_i8b,int(size(saved),i8b),status)
     call require_ok(status)
     call require_ok(merge(0,1,all(saved==values)))
#ifdef RAR_POPIII_L_MPI
     call require_ok(merge(0,1,rar_lmpi_header_ok))
     rar_lmpi_source_ok=.true.
     if(myid==1)write(*,*) 'RAR_LCDM_PRIMORDIAL_RESTART_TEST_V1',ncpu,nstep_coarse
#endif
     if(myid==1)write(*,*) 'STELLAR_SOURCE_RESTART_IDENTITY_PASS'
  endif
contains
  subroutine require_ok(local_status)
    integer,intent(in)::local_status
    integer::global_status,info
    call MPI_Allreduce(abs(local_status),global_status,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(global_status/=0.or.info/=0)then
       if(myid==1)write(*,*) 'ERROR: stellar source restart identity mismatch or invalid source input'
       call MPI_Abort(MPI_COMM_WORLD,1,info)
    endif
  end subroutine require_ok
end subroutine stellar_feedback_hdf5_identity

subroutine dust_mass_hdf5_identity(grp,writing)
#ifdef SNRT_CHIMES
  use snrt_chimes_runtime, only: chimes_live_identity
#endif
  use amr_commons
  use hydro_parameters, only: idust_species,idust_bins,idust_shock,idust_fresh,idust_iron, &
       dust_relative_motion,idust_momentum,ndust_phase,dust_drag_collision_cross_section_cm2
  use dust_iron_compare, only: iron_material_identity,iron_identity_n,fe_optics_identity,fe_optics_identity_n
  use hydro_parameters, only: idust_pah
  use dust_mass_physics, only: dust_pah_enabled,dust_pah_condensation,dust_pah_hydrogenated
  use dust_mass_physics, only: dust_fe_photon_comparison,dust_fe_photon_identity,dust_fe_uv_enabled
  use dust_iron_photons, only: fe_photon_data_identity
  use dust_pah_live_model, only: pah_live_identity
  use ramses_hdf5_io
  use dust_mass_physics, only: dust_mass_enabled,dust_mass_identity,dust_composition_enabled,dust_cooling, &
       dust_two_size_enabled,dust_size_identity,dust_optics_enabled, &
       dust_sublimation_enabled,dust_sublimation_identity,dust_silicate_sublimation_enabled, &
       dust_iron_enabled,dust_fe_condensation,dust_fe_sticking,dust_fe_kinetics, &
       dust_fe_sputter_coeff,dust_fe_sputter_min_t,dust_fe_sputter_max_t,dust_fe_max_temperature,dust_fe_max_primary_ev
  use dust_element_cooling, only: cie_n,wss09_identity
#ifdef SNRT
  use snrt_atomic_cooling, only: atomic_identity
#endif
  use dust_composition_material, only: dust_material_composition_enabled,dl01_n,dl01_t,dust_material_identity, &
       dust_olivine_phase_identity
  use snrt_dust_contract, only: snrt_dust_contract_temperature_k,snrt_dust_contract_number_temperature
  use dust_composition_optics, only: d03_identity_size,d03_identity
  implicit none
  integer(HID_T),intent(in)::grp
  logical,intent(in)::writing
  real(dp)::values(13),saved(13)
  real(dp)::dynamics(9),saved_dynamics(9)
  real(dp),allocatable::pah(:),saved_pah(:),pah_definition(:)
  real(dp)::extra(4),saved_extra(4)
  real(dp),allocatable::iron(:),saved_iron(:)
  real(dp)::atomic(18),saved_atomic(18)
  real(dp)::sizes(16),saved_sizes(16)
  real(dp)::sublimation(6),saved_sublimation(6)
  real(dp)::olivine_phase(15),saved_olivine_phase(15)
  real(dp)::material(1+3*dl01_n),saved_material(1+3*dl01_n)
  real(dp)::optics(d03_identity_size),saved_optics(d03_identity_size)
  real(dp)::cie_a(15*cie_n+30),cie_b(10*cie_n),saved_a(15*cie_n+30),saved_b(10*cie_n)
  integer::status,bad,all_bad,info,pah_first,pah_last
  logical::exists,extended,uses_cie,uses_atomic,uses_chimes,pah_dataset,pah_attribute
#ifdef SNRT_CHIMES
  real(dp)::chemical(324),saved_chemical(324)
#endif
  include 'mpif.h'
  values=dust_mass_identity();bad=0
  ! Version 1: absolute p_d, total rho/p/E, all-component KE, common-T bulk
  ! enthalpy, first-order conserved faces and conservative prolongation.
  dynamics=[1d0,real(idust_momentum,dp),real(ndust_phase,dp),3d0,1d0,1d0,1d0, &
       dust_drag_collision_cross_section_cm2,1d0] ! last: PAH equal-volume carbon sphere
  if(writing)then
     if(dust_relative_motion)call hdf5_write_attr_1d_dp(grp,'dust_absolute_phase_dynamics',dynamics,size(dynamics))
  else
     exists=.false.
     call h5aexists_f(grp,'dust_absolute_phase_dynamics',exists,status)
     if(status/=0.or.(exists.neqv.dust_relative_motion))bad=1
     if(exists.and.dust_relative_motion.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_absolute_phase_dynamics',saved_dynamics,size(dynamics),status)
        if(status/=0)then
           bad=1
        else if(any(saved_dynamics/=dynamics))then
           bad=1
        endif
     endif
  endif
  if(dust_pah_enabled())then
     call pah_live_identity(pah_definition,status)
     if(status/=0)call MPI_ABORT(MPI_COMM_WORLD,11,info)
     pah=[real(idust_pah,dp),dust_pah_condensation,pah_definition]
     allocate(saved_pah(size(pah)))
  endif
  allocate(iron(6+iron_identity_n+fe_optics_identity_n+merge(12,0,dust_fe_kinetics)))
  ! Kinetics appends its exact law. The embedded material identity separately
  ! versions the zero-temperature continuation; old material restarts reject.
  iron(1:6)=[1d0,real(idust_iron,dp),dust_fe_condensation,dust_fe_max_temperature,dust_fe_max_primary_ev, &
       merge(1d0,0d0,dust_fe_kinetics)]
  call iron_material_identity(iron(7:6+iron_identity_n))
  iron(7+iron_identity_n:6+iron_identity_n+fe_optics_identity_n)=fe_optics_identity()
  if(dust_fe_kinetics)iron(size(iron)-11:)=[dust_fe_sticking,dust_fe_sputter_coeff, &
       dust_fe_sputter_min_t,dust_fe_sputter_max_t,56d0,31557600d0,1d0] ! final: resolved clumping C2
  ! Opt-in photon closures extend the identity; old Fe restarts retain their
  ! original vector. Never switch UV charge cycles/full-retention on restart.
  if(dust_fe_photon_comparison())iron=[iron,dust_fe_photon_identity()]
  if(dust_fe_uv_enabled())iron=[iron,fe_photon_data_identity()]
  allocate(saved_iron(size(iron)))
  sublimation=dust_sublimation_identity()
  if(dust_silicate_sublimation_enabled())then
     call dust_olivine_phase_identity(olivine_phase,status)
     if(status/=0)call MPI_ABORT(MPI_COMM_WORLD,11,info)
  endif
  call dust_material_identity(any(snrt_dust_contract_temperature_k(1:snrt_dust_contract_number_temperature) &
       >dl01_t(dl01_n)),material)
  optics=d03_identity()
  uses_atomic=trim(dust_cooling)=='snrt_hhe_cie_metals'
  uses_chimes=trim(dust_cooling)=='chimes_neq_v1'
#ifdef SNRT_CHIMES
  if(uses_chimes)then
     call chimes_live_identity(chemical,status)
     if(status/=0)then
        if(myid==1)write(*,*)'ERROR: CHIMES table/ABI identity unavailable'
        call MPI_ABORT(MPI_COMM_WORLD,31,info)
     endif
  endif
#endif
  uses_cie=trim(dust_cooling)=='wss09_cie'.or.uses_atomic
  atomic=0
#ifdef SNRT
  atomic=atomic_identity()
#endif
  extended=dust_composition_enabled().or.trim(dust_cooling)/='none'
  extra=[1d0,merge(2d0,1d0,dust_composition_enabled()), &
       merge(1d0,0d0,trim(dust_cooling)=='depleted_scalar'),real(idust_species,dp)]
  sizes=[dust_size_identity(),real(idust_bins,dp),real(idust_shock,dp),real(idust_fresh,dp)]
  if(dust_two_size_enabled())extra(2)=3d0
  if(uses_cie)then
     extra(3)=2d0
     call wss09_identity(cie_a,cie_b)
  endif
  if(uses_atomic)extra(3)=3d0
  if(uses_chimes)extra(3)=4d0
  if(writing)then
     if(dust_pah_enabled())then
        if(dust_pah_hydrogenated())then
           ! H-resolved rates exceed the legacy HDF5 object-header attribute
           ! limit. Store one distributed dataset, not truncated coefficients
           ! or a weaker path-only identity. Older PAH formats stay unchanged.
           pah_first=int(int(size(pah),i8b)*int(myid-1,i8b)/int(ncpu,i8b))+1
           pah_last=int(int(size(pah),i8b)*int(myid,i8b)/int(ncpu,i8b))
           call hdf5_write_dataset_1d_dp(grp,'dust_pah_absolute_comparison',pah(pah_first:pah_last), &
                pah_last-pah_first+1,int(pah_first-1,i8b),int(size(pah),i8b))
           ! The legacy writer has no status return. Check this restart-
           ! critical payload immediately, so failed I/O cannot mark a dump
           ! complete. All ranks read the same small physical definition.
           call hdf5_read_dataset_1d_dp_checked(grp,'dust_pah_absolute_comparison',saved_pah, &
                size(pah),0_i8b,int(size(pah),i8b),status)
           if(status/=0)then
              bad=1
           else if(any(saved_pah/=pah))then
              bad=1
           endif
           call MPI_ALLREDUCE(bad,all_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
           if(all_bad/=0.or.info/=0)then
              if(myid==1)write(*,*)'ERROR: PAH H-state checkpoint identity write failed'
              call MPI_ABORT(MPI_COMM_WORLD,11,info)
           endif
        else
           call hdf5_write_attr_1d_dp(grp,'dust_pah_absolute_comparison',pah,size(pah))
        endif
     endif
     if(dust_iron_enabled())call hdf5_write_attr_1d_dp(grp,'dust_iron_electric_comparison',iron,size(iron))
     if(dust_mass_enabled)call hdf5_write_attr_1d_dp(grp,'dust_mass_values',values,13)
     if(dust_sublimation_enabled())call hdf5_write_attr_1d_dp(grp,'dust_sublimation_values',sublimation,6)
     if(dust_silicate_sublimation_enabled()) &
          call hdf5_write_attr_1d_dp(grp,'dust_olivine_phase',olivine_phase,15)
     if(extended)call hdf5_write_attr_1d_dp(grp,'dust_composition_values',extra,4)
     if(dust_two_size_enabled())call hdf5_write_attr_1d_dp(grp,'dust_size_values',sizes,size(sizes))
     if(dust_material_composition_enabled())call hdf5_write_attr_1d_dp(grp,'dust_material_composition',material,size(material))
     if(dust_optics_enabled())call hdf5_write_attr_1d_dp(grp,'dust_optics_d03',optics,size(optics))
     if(uses_atomic)call hdf5_write_attr_1d_dp(grp,'dust_atomic_cooling',atomic,size(atomic))
#ifdef SNRT_CHIMES
     if(uses_chimes)call hdf5_write_attr_1d_dp(grp,'dust_chimes_neq',chemical,size(chemical))
#endif
     if(uses_cie)then
        call hdf5_write_attr_1d_dp(grp,'dust_cie_hhe_values',cie_a,size(cie_a))
        call hdf5_write_attr_1d_dp(grp,'dust_cie_metal_values',cie_b,size(cie_b))
     endif
  else
     pah_attribute=.false.;pah_dataset=.false.
     call h5aexists_f(grp,'dust_pah_absolute_comparison',pah_attribute,status)
     if(status/=0)bad=1
     call h5lexists_f(grp,'dust_pah_absolute_comparison',pah_dataset,status)
     if(status/=0)bad=1
     if((pah_attribute.neqv.(dust_pah_enabled().and..not.dust_pah_hydrogenated())).or. &
          (pah_dataset.neqv.dust_pah_hydrogenated()))bad=1
     ! The dataset read is collective: no rank may skip it alone after a
     ! metadata error (including a preceding dust-dynamics mismatch).
     call MPI_ALLREDUCE(bad,all_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
     if(all_bad/=0.or.info/=0)then
        if(myid==1)write(*,*)'ERROR: PAH/dust checkpoint identity layout mismatch'
        call MPI_ABORT(MPI_COMM_WORLD,11,info)
     endif
     if(dust_pah_enabled())then
        if(dust_pah_hydrogenated())then
           call hdf5_read_dataset_1d_dp_checked(grp,'dust_pah_absolute_comparison',saved_pah, &
                size(pah),0_i8b,int(size(pah),i8b),status)
        else
           call hdf5_read_attr_1d_dp_checked(grp,'dust_pah_absolute_comparison',saved_pah,size(saved_pah),status)
        endif
        if(status/=0)then
           bad=1
        else if(any(saved_pah/=pah))then
           bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_iron_electric_comparison',exists,status)
     if(status/=0.or.(exists.neqv.dust_iron_enabled()))bad=1
     if(exists.and.dust_iron_enabled().and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_iron_electric_comparison',saved_iron,size(saved_iron),status)
        if(status/=0)then
           bad=1
        else if(any(saved_iron/=iron))then
           bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_olivine_phase',exists,status)
     if(status/=0.or.(exists.neqv.dust_silicate_sublimation_enabled()))bad=1
     if(exists.and.dust_silicate_sublimation_enabled().and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_olivine_phase',saved_olivine_phase,15,status)
        if(status/=0)then
           bad=1
        else if(any(saved_olivine_phase/=olivine_phase))then
           bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_sublimation_values',exists,status)
     if(status/=0.or.(exists.neqv.dust_sublimation_enabled()))bad=1
     if(exists.and.dust_sublimation_enabled().and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_sublimation_values',saved_sublimation,6,status)
        if(status/=0)then
           bad=1
        else if(any(saved_sublimation/=sublimation))then
           bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_chimes_neq',exists,status)
     if(status/=0.or.(exists.neqv.uses_chimes))bad=1
#ifdef SNRT_CHIMES
     if(exists.and.uses_chimes.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_chimes_neq',saved_chemical,size(saved_chemical),status)
        if(status/=0)then
           bad=1
        else if(any(saved_chemical/=chemical))then
           bad=1
        endif
     endif
#endif
     exists=.false.
     call h5aexists_f(grp,'dust_mass_values',exists,status)
     if(status/=0)bad=1
     if(exists.neqv.dust_mass_enabled)bad=1
     if(exists.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_mass_values',saved,13,status)
        if(status/=0)bad=1
        if(status==0)then
           if(any(saved/=values))bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_composition_values',exists,status)
     if(status/=0.or.(exists.neqv.extended))bad=1
     if(exists.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_composition_values',saved_extra,4,status)
        if(status/=0)bad=1
        if(status==0)then
           if(any(saved_extra/=extra))bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_size_values',exists,status)
     if(status/=0.or.(exists.neqv.dust_two_size_enabled()))bad=1
     if(exists.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_size_values',saved_sizes,size(saved_sizes),status)
        if(status/=0)then
           bad=1
        else if(any(saved_sizes/=sizes))then
           bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_material_composition',exists,status)
     if(status/=0.or.(exists.neqv.dust_material_composition_enabled()))bad=1
     if(exists.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_material_composition',saved_material,size(saved_material),status)
        if(status/=0)then
           bad=1
        else if(any(saved_material/=material))then
           bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_optics_d03',exists,status)
     if(status/=0.or.(exists.neqv.dust_optics_enabled()))bad=1
     if(exists.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_optics_d03',saved_optics,size(saved_optics),status)
        if(status/=0)then
           bad=1
        else if(any(saved_optics/=optics))then
           bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_cie_hhe_values',exists,status)
     if(status/=0.or.(exists.neqv.uses_cie))bad=1
     if(exists.and.uses_cie.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_cie_hhe_values',saved_a,size(saved_a),status)
        if(status/=0)then
           bad=1
        else if(any(saved_a/=cie_a))then
           bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_cie_metal_values',exists,status)
     if(status/=0.or.(exists.neqv.uses_cie))bad=1
     if(exists.and.uses_cie.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_cie_metal_values',saved_b,size(saved_b),status)
        if(status/=0)then
           bad=1
        else if(any(saved_b/=cie_b))then
           bad=1
        endif
     endif
     exists=.false.
     call h5aexists_f(grp,'dust_atomic_cooling',exists,status)
     if(status/=0.or.(exists.neqv.uses_atomic))bad=1
     if(exists.and.uses_atomic.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'dust_atomic_cooling',saved_atomic,size(saved_atomic),status)
        if(status/=0)then
           bad=1
        else if(any(saved_atomic/=atomic))then
           bad=1
        endif
     endif
     call MPI_ALLREDUCE(bad,all_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
     if(all_bad/=0.or.info/=0)then
        if(myid==1)write(*,*)'ERROR: dust mass-evolution restart identity mismatch'
        call MPI_ABORT(MPI_COMM_WORLD,11,info)
     endif
  endif
end subroutine dust_mass_hdf5_identity

subroutine cosmic_ray_hdf5_identity(grp,writing)
  use amr_commons
  use ramses_hdf5_io
  use cosmic_ray_physics, only: cr_enabled,cr_identity
  implicit none
  integer(HID_T),intent(in)::grp
  logical,intent(in)::writing
  real(dp)::values(6),saved(6)
  integer::status,bad,all_bad,info
  logical::exists
  include 'mpif.h'
  values=cr_identity();bad=0
  if(writing)then
     if(cr_enabled)call hdf5_write_attr_1d_dp(grp,'cosmic_ray_values',values,6)
  else
     exists=.false.
     call h5aexists_f(grp,'cosmic_ray_values',exists,status)
     if(status/=0)bad=1
     if(exists.neqv.cr_enabled)bad=1
     if(exists.and.status==0)then
        call hdf5_read_attr_1d_dp_checked(grp,'cosmic_ray_values',saved,6,status)
        if(status/=0)bad=1
        if(status==0)then
           if(any(saved/=values))bad=1
        endif
     endif
     call MPI_ALLREDUCE(bad,all_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
     if(all_bad/=0)then
        if(myid==1)write(*,*)'ERROR: CR model/source/SF restart identity mismatch'
        call MPI_ABORT(MPI_COMM_WORLD,10,info)
     endif
  endif
end subroutine cosmic_ray_hdf5_identity

subroutine bimond_hdf5_identity(grp,writing)
  use amr_commons
  use ramses_hdf5_io
  implicit none
  include 'mpif.h'
  integer(HID_T),intent(in)::grp
  logical,intent(in)::writing
  integer::enabled,stored,status,schema,twins,info,bad,all_bad
  logical::exists
  real(dp)::values(10),saved(10)
  enabled=merge(1,0,use_bimond)
  bad=0
  exists=.false.
  schema=0
  twins=0
  if(writing)then
     call hdf5_write_attr_int(grp,'bimond_enabled',enabled)
  else
     call h5aexists_f(grp,'bimond_enabled',exists,status)
     if(status/=0)bad=1
     stored=0
     if(exists.and.status==0)then
        call hdf5_read_attr_int_checked(grp,'bimond_enabled',stored,status)
        if(status/=0)bad=1
     endif
     if(stored/=enabled)bad=1
     call require_identity
  endif
  if(enabled==0)return
  values=[a0_mond,dble(mond_mu_type),dble(mond_type), &
       units_length,units_density,units_time,boxlen,g_ext_mond]
  if(writing)then
     call hdf5_write_attr_int(grp,'bimond_nr_schema',merge(2,1,bimond_rational))
     call hdf5_write_attr_int(grp,'bimond_twin_matter',merge(1,0,bimond_twin_matter))
     call hdf5_write_attr_1d_dp(grp,'bimond_nr_values',values,size(values))
  else
     call hdf5_read_attr_int_checked(grp,'bimond_nr_schema',schema,status)
     if(status/=0.or.schema/=merge(2,1,bimond_rational))bad=1
     call hdf5_read_attr_int_checked(grp,'bimond_twin_matter',twins,status)
     if(status/=0.or.twins/=merge(1,0,bimond_twin_matter))bad=1
     call hdf5_read_attr_1d_dp_checked(grp,'bimond_nr_values',saved,size(saved),status)
     if(status/=0)bad=1
     if(status==0)then
        if(any(saved/=values))bad=1
     endif
     call require_identity
     if(myid==1)write(*,'(A)') ' BIMOND_RESTART_IDENTITY_PASS'
  endif
contains
  subroutine require_identity
    call MPI_ALLREDUCE(bad,all_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(all_bad/=0.or.info/=0)then
       if(myid==1)write(*,'(A)') 'ERROR: BIMOND checkpoint model identity missing or mismatched'
       call hdf5_restart_abort
    endif
  end subroutine require_identity
end subroutine bimond_hdf5_identity

! Keep cloud identity independent of source-mode bits and clock schema.
! IDs 1 denote the full side of a cubical top-hat, in comoving code length.
subroutine qumond_cloud_hdf5_identity(grp,writing)
  use poisson_commons, only: qh_cloud_ready,qh_cloud_width,qh_cloud_recorded,qh_cloud_saved
  use amr_commons, only: dp,myid,boxlen
  use ramses_hdf5_io
  use iso_fortran_env, only: output_unit
  implicit none
  include 'mpif.h'
  integer(HID_T),intent(in)::grp
  logical,intent(in)::writing
  character(40),parameter::names(6)=[character(40)::'qumond_cloud_schema','qumond_cloud_kernel', &
       'qumond_cloud_units','qumond_particle_cloud_width','qumond_sink_cloud_width','qumond_cloud_boxlen']
  integer(HID_T)::attr,space,dtype,actual
  integer(HSIZE_T)::dims(1)
  integer::i,rc,exists_mask,mask_min,mask_max,tag
  real(dp)::values(3),v
  logical::exists,equal
  dims=1
  if(writing)then
     if(.not.qh_cloud_ready)call abort_identity('uninitialized')
     values=[qh_cloud_width,boxlen]
     call h5screate_simple_f(1,dims,space,rc)
     if(rc/=0)call abort_identity('dataspace')
  else
     exists_mask=0
     do i=1,size(names)
        call h5aexists_f(grp,trim(names(i)),exists,rc)
        if(rc/=0)call abort_identity(names(i))
        if(exists)exists_mask=ibset(exists_mask,i-1)
     enddo
     call MPI_Allreduce(exists_mask,mask_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,rc)
     if(rc/=MPI_SUCCESS)call abort_identity('MPI minimum')
     call MPI_Allreduce(exists_mask,mask_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,rc)
     if(rc/=MPI_SUCCESS.or.mask_min/=mask_max)call abort_identity('inconsistent attribute presence')
     qh_cloud_recorded=.false.
     if(mask_min==0)return
     if(mask_min/=63)call abort_identity('partial cloud metadata')
  endif
  do i=1,size(names)
     dtype=H5T_NATIVE_INTEGER
     if(i>3)dtype=H5T_NATIVE_DOUBLE
     if(writing)then
        call h5acreate_f(grp,trim(names(i)),dtype,space,attr,rc)
        if(rc/=0)call abort_identity(names(i))
        if(i<=3)then
           call h5awrite_f(attr,dtype,1,dims,rc)
        else
           call h5awrite_f(attr,dtype,values(i-3),dims,rc)
        endif
        if(rc/=0)call abort_identity(names(i))
     else
        call h5aopen_f(grp,trim(names(i)),attr,rc)
        if(rc/=0)call abort_identity(names(i))
        call h5aget_type_f(attr,actual,rc)
        if(rc/=0)call abort_identity(names(i))
        call h5tequal_f(actual,dtype,equal,rc)
        if(rc/=0.or..not.equal)call abort_identity(names(i))
        call h5tclose_f(actual,rc)
        if(rc/=0)call abort_identity(names(i))
        if(i<=3)then
           call hdf5_read_attr_int_checked(grp,trim(names(i)),tag,rc)
           if(rc/=0.or.tag/=1)call abort_identity(names(i))
        else
           call hdf5_read_attr_dp_checked(grp,trim(names(i)),v,rc)
           if(rc/=0)call abort_identity(names(i))
           values(i-3)=v
        endif
     endif
     call h5aclose_f(attr,rc)
     if(rc/=0)call abort_identity(names(i))
  enddo
  if(writing)then
     call h5sclose_f(space,rc)
     if(rc/=0)call abort_identity('close dataspace')
  else
     if(values(3)/=boxlen)call abort_identity('box length')
     qh_cloud_saved=values(1:2)
     qh_cloud_recorded=.true.
  endif
contains
  subroutine abort_identity(why)
    character(*),intent(in)::why
    write(*,*)'FATAL: QUMOND cloud HDF5 identity ',myid,trim(why)
    flush(output_unit)
    call hdf5_restart_abort
  end subroutine
end subroutine qumond_cloud_hdf5_identity

subroutine backup_header_hdf5()
  use amr_commons
  use poisson_commons, only: qh_evolve,qumond_checkpoint_source_mode,qh_sink_capture,qh_capture_source_bit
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
  integer :: generation, header_oct_count
#ifndef WITHOUTMPI
  integer :: count_error
#endif

  call hdf5_create_group('/header', grp_id)
  if(rar_early_gas_refine)then
     call hdf5_write_attr_int(grp_id,'rar_early_gas_level',rar_birth_level)
     call hdf5_write_attr_dp(grp_id,'rar_early_gas_cut',rar_birth_cut)
  endif
  if(qh_evolve)then
     call qumond_check_checkpoint(generation)
     if(pic)call qumond_cloud_hdf5_identity(grp_id,.true.)
     call hdf5_write_attr_int(grp_id, 'qumond_sync_schema', 2)
     ! Mark capture policy on disk while keeping the material source mode
     ! used by the stellar and gravity modules unchanged.
     call hdf5_write_attr_int(grp_id, 'qumond_source_mode', &
          ior(qumond_checkpoint_source_mode(),merge(qh_capture_source_bit,0,qh_sink_capture)))
     if(rar_composite_birth)call hdf5_write_attr_int(grp_id,'qumond_birth_level',rar_birth_level)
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
  ! Match the G451 HDF5 repartitioner. The scalar counts owned octs
  ! on MPI rank zero at output. The per-level ngrid_per_cpu arrays
  ! describe all ranks. The allocator counter may include ghosts and
  ! may still hold the count from the most recent restart or defrag.
  header_oct_count = sum(numbl(myid,1:nlevelmax))
#ifndef WITHOUTMPI
  call MPI_BCAST(header_oct_count, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, count_error)
  if(count_error /= MPI_SUCCESS) call hdf5_restart_abort
#endif
  call hdf5_write_attr_int(grp_id, 'ngrid_current', header_oct_count)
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
     ! Flatten 2D arrays column-major: ksec_wall(nbinodes, ncols), ksec_next(nbinodes, ncols)
     block
        integer :: nw_cols, nn_cols, nw_total, nn_total
        real(dp), allocatable :: wall_flat(:)
        integer, allocatable :: next_flat(:)
        nw_cols = max(ksec_kmax - 1, 1)
        nn_cols = ksec_kmax
        nw_total = ksec_nbinodes * nw_cols
        nn_total = ksec_nbinodes * nn_cols
        allocate(wall_flat(nw_total))
        allocate(next_flat(nn_total))
        wall_flat = reshape(ksec_wall(1:ksec_nbinodes, 1:nw_cols), (/nw_total/))
        next_flat = reshape(ksec_next(1:ksec_nbinodes, 1:nn_cols), (/nn_total/))
        call hdf5_write_dataset_serial_dp(grp_id, 'ksec_wall', wall_flat, nw_total, myid)
        call hdf5_write_dataset_serial_int(grp_id, 'ksec_next', next_flat, nn_total, myid)
        deallocate(wall_flat, next_flat)
     end block
     ! CPU bounding boxes
     block
        real(dp), allocatable :: cpubox_flat(:)
        integer :: ncb
        ncb = ncpu * ndim
        allocate(cpubox_flat(ncb))
        cpubox_flat = reshape(bisec_cpubox_min(1:ncpu, 1:ndim), (/ncb/))
        call hdf5_write_dataset_serial_dp(grp_id, 'bisec_cpubox_min', cpubox_flat, ncb, myid)
        cpubox_flat = reshape(bisec_cpubox_max(1:ncpu, 1:ndim), (/ncb/))
        call hdf5_write_dataset_serial_dp(grp_id, 'bisec_cpubox_max', cpubox_flat, ncb, myid)
        deallocate(cpubox_flat)
     end block
  else
     ! Keep the conventional high part for existing tools. The two
     ! residuals preserve quad-precision Hilbert boundaries on restart.
     block
        real(dp), allocatable :: bkey_dp(:), bkey_middle(:), bkey_low(:)
        real(qdp) :: remainder
        integer :: nd
        nd = ndomain + 1
        allocate(bkey_dp(nd), bkey_middle(nd), bkey_low(nd))
        do i = 0, ndomain
           bkey_dp(i+1) = real(bound_key(i), dp)
           remainder = bound_key(i) - real(bkey_dp(i+1), qdp)
           bkey_middle(i+1) = real(remainder, dp)
           bkey_low(i+1) = real(remainder - real(bkey_middle(i+1), qdp), dp)
        end do
        call hdf5_write_dataset_serial_dp(grp_id, 'bound_key', bkey_dp, nd, myid)
        call hdf5_write_dataset_serial_dp(grp_id, 'bound_key_middle', bkey_middle, nd, myid)
        call hdf5_write_dataset_serial_dp(grp_id, 'bound_key_low', bkey_low, nd, myid)
     end block
  end if
  call hdf5_close_group(grp_id)

  ! Compute nlevelmax_file (max level with grids > 0)
  nlevelmax_file = 0
  do ilevel = 1, nlevelmax
     block
        integer :: ngtmp
        call MPI_ALLREDUCE(numbl(myid, ilevel), ngtmp, 1, MPI_INTEGER, &
             MPI_SUM, MPI_COMM_WORLD, info)
        if(ngtmp > 0) nlevelmax_file = ilevel
     end block
  end do

  ! Per-level AMR data
  call hdf5_create_group('/amr', grp_id)
  call hdf5_write_attr_int(grp_id, 'nlevelmax_file', nlevelmax_file)
  call hdf5_close_group(grp_id)

  do ilevel = 1, nlevelmax
     ! Count local grids at this level (only active, not boundary)
     ngrid_loc = numbl(myid, ilevel)

     ! Allgather to compute global total and offset
     call MPI_ALLGATHER(ngrid_loc, 1, MPI_INTEGER, ngrid_all, 1, MPI_INTEGER, &
          MPI_COMM_WORLD, info)
     ngrid_total = 0
     offset_grid = 0
     do i = 1, ncpu
        if(i < myid) offset_grid = offset_grid + ngrid_all(i)
        ngrid_total = ngrid_total + ngrid_all(i)
     end do

     if(ngrid_total == 0) cycle

     ! Create level group
     write(lvl_str, '(I0)') ilevel
     grp_name = '/amr/level_'//trim(lvl_str)
     call hdf5_create_group(grp_name, lvl_grp_id)

     ! Store ngrid_per_cpu as attribute
     call hdf5_write_attr_int(lvl_grp_id, 'ngrid_total', int(ngrid_total))

     ! Allocate and fill buffers
     ! xg: grid positions [ngrid_loc * ndim], stored as ndim separate datasets
     if(ngrid_loc > 0) then
        allocate(xg_buf(ngrid_loc))
        allocate(son_flag_buf(ngrid_loc * twotondim))
        allocate(cpu_map_buf(ngrid_loc * twotondim))
     else
        allocate(xg_buf(1))
        allocate(son_flag_buf(1))
        allocate(cpu_map_buf(1))
     end if

     ! Write grid positions (ndim datasets)
     do idim = 1, ndim
        igrid = headl(myid, ilevel)
        do i = 1, ngrid_loc
           xg_buf(i) = xg(igrid, idim)
           igrid = next(igrid)
        end do
        write(lvl_str, '(I0)') idim
        call hdf5_write_dataset_1d_dp(lvl_grp_id, 'xg_'//trim(lvl_str), &
             xg_buf, ngrid_loc, offset_grid, ngrid_total)
     end do

     ! Write son_flag (0=leaf, >0=refined) and cpu_map per cell
     ! Layout: twotondim contiguous blocks, each of ngrid_total
     ncells_total = ngrid_total * twotondim
     offset_cells = offset_grid * twotondim

     igrid = headl(myid, ilevel)
     do i = 1, ngrid_loc
        do ind = 1, twotondim
           ! son_flag: 0 if no son, 1 if has son
           if(son(ICELL_OF(igrid,ind)) > 0) then
              son_flag_buf((i-1)*twotondim + ind) = 1
           else
              son_flag_buf((i-1)*twotondim + ind) = 0
           end if
           cpu_map_buf((i-1)*twotondim + ind) = cpu_map(ICELL_OF(igrid,ind))
        end do
        igrid = next(igrid)
     end do

     call hdf5_write_dataset_1d_int(lvl_grp_id, 'son_flag', &
          son_flag_buf, ngrid_loc * twotondim, offset_cells, ncells_total)
     call hdf5_write_dataset_1d_int(lvl_grp_id, 'cpu_map', &
          cpu_map_buf, ngrid_loc * twotondim, offset_cells, ncells_total)

     ! Write ngrid_per_cpu as dataset (so we know how to split on read)
     call hdf5_write_dataset_serial_int(lvl_grp_id, 'ngrid_per_cpu', ngrid_all, ncpu, myid)

     deallocate(xg_buf, son_flag_buf, cpu_map_buf)
     call hdf5_close_group(lvl_grp_id)
  end do

  deallocate(ngrid_all)

end subroutine backup_amr_hdf5

!###########################################################################
! Hydro: per-level uold (raw conservative variables)
!###########################################################################
subroutine backup_hydro_hdf5()
  use amr_commons
  use hydro_commons
  use ramses_hdf5_io
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer :: ilevel, i, igrid, ind, ivar, info
  integer :: ngrid_loc
  integer, allocatable :: ngrid_all(:)
  integer(i8b) :: ncells_total, offset_cells, ngrid_total
  real(dp), allocatable :: ubuf(:)
  integer(HID_T) :: grp_id, lvl_grp_id
  character(len=40) :: grp_name
  character(len=10) :: lvl_str, var_str

  allocate(ngrid_all(ncpu))

  call hdf5_create_group('/hydro', grp_id)
  call hdf5_close_group(grp_id)

  do ilevel = 1, nlevelmax
     ngrid_loc = numbl(myid, ilevel)
     call MPI_ALLGATHER(ngrid_loc, 1, MPI_INTEGER, ngrid_all, 1, MPI_INTEGER, &
          MPI_COMM_WORLD, info)
     ngrid_total = 0
     do i = 1, ncpu
        ngrid_total = ngrid_total + ngrid_all(i)
     end do
     if(ngrid_total == 0) cycle

     ncells_total = ngrid_total * twotondim
     offset_cells = 0
     do i = 1, myid - 1
        offset_cells = offset_cells + int(ngrid_all(i), i8b) * twotondim
     end do

     write(lvl_str, '(I0)') ilevel
     grp_name = '/hydro/level_'//trim(lvl_str)
     call hdf5_create_group(grp_name, lvl_grp_id)

     ! Write uold: one dataset per variable, each of size ncells_total
     ! Data layout: grid-major ordering (all cells of grid i, then grid i+1)
     if(ngrid_loc > 0) then
        allocate(ubuf(ngrid_loc * twotondim))
     else
        allocate(ubuf(1))
     end if

     do ivar = 1, nvar_all
        igrid = headl(myid, ilevel)
        do i = 1, ngrid_loc
           do ind = 1, twotondim
              ubuf((i-1)*twotondim + ind) = uold(ICELL_OF(igrid,ind), ivar)
           end do
           igrid = next(igrid)
        end do
        write(var_str, '(I0)') ivar
        call hdf5_write_dataset_1d_dp(lvl_grp_id, 'uold_'//trim(var_str), &
             ubuf, ngrid_loc * twotondim, offset_cells, ncells_total)
     end do

     deallocate(ubuf)
     call hdf5_close_group(lvl_grp_id)
  end do

  deallocate(ngrid_all)

end subroutine backup_hydro_hdf5

!###########################################################################
! Poisson: per-level phi and f
!###########################################################################
subroutine backup_poisson_hdf5()
  use amr_commons
  use poisson_commons
  use ramses_hdf5_io
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer :: ilevel, i, igrid, ind, idim, info
  integer :: ngrid_loc
  integer :: bimond_field, bimond_cell
  integer, allocatable :: ngrid_all(:)
  integer(i8b) :: ncells_total, offset_cells, ngrid_total
  real(dp), allocatable :: pbuf(:)
  integer(HID_T) :: grp_id, lvl_grp_id
  character(len=40) :: grp_name
  character(len=40) :: bimond_field_name
  character(len=10) :: lvl_str, dim_str

  allocate(ngrid_all(ncpu))

  call hdf5_create_group('/gravity', grp_id)
  call hdf5_close_group(grp_id)

  do ilevel = 1, nlevelmax
     ngrid_loc = numbl(myid, ilevel)
     call MPI_ALLGATHER(ngrid_loc, 1, MPI_INTEGER, ngrid_all, 1, MPI_INTEGER, &
          MPI_COMM_WORLD, info)
     ngrid_total = 0
     do i = 1, ncpu
        ngrid_total = ngrid_total + ngrid_all(i)
     end do
     if(ngrid_total == 0) cycle

     ncells_total = ngrid_total * twotondim
     offset_cells = 0
     do i = 1, myid - 1
        offset_cells = offset_cells + int(ngrid_all(i), i8b) * twotondim
     end do

     write(lvl_str, '(I0)') ilevel
     grp_name = '/gravity/level_'//trim(lvl_str)
     call hdf5_create_group(grp_name, lvl_grp_id)

     if(ngrid_loc > 0) then
        allocate(pbuf(ngrid_loc * twotondim))
     else
        allocate(pbuf(1))
     end if

     ! Write phi
     igrid = headl(myid, ilevel)
     do i = 1, ngrid_loc
        do ind = 1, twotondim
           pbuf((i-1)*twotondim + ind) = phi(ICELL_OF(igrid,ind))
        end do
        igrid = next(igrid)
     end do
     call hdf5_write_dataset_1d_dp(lvl_grp_id, 'phi', &
          pbuf, ngrid_loc * twotondim, offset_cells, ncells_total)

     ! Write force components
     do idim = 1, ndim
        igrid = headl(myid, ilevel)
        do i = 1, ngrid_loc
           do ind = 1, twotondim
              pbuf((i-1)*twotondim + ind) = f(ICELL_OF(igrid,ind), idim)
           end do
           igrid = next(igrid)
        end do
        write(dim_str, '(I0)') idim
        call hdf5_write_dataset_1d_dp(lvl_grp_id, 'f_'//trim(dim_str), &
             pbuf, ngrid_loc * twotondim, offset_cells, ncells_total)
     end do

     ! Optional BIMOND source and twin-field output shares the normal dump
     ! schedule. Intermediate potentials are reconstructed rather than read
     ! from checkpoint state in a future admitted restart path.
     if(bimond_output_fields.and.bimond_fields_ready.and.ilevel==levelmin)then
        do bimond_field=1,8
           if(bimond_rational.and.bimond_field==3)cycle
           select case(bimond_field)
           case(1); bimond_field_name='bimond_rho_ordinary'
           case(2); bimond_field_name='bimond_rho_twin'
           case(3); bimond_field_name='bimond_rho_phantom'
           case(4); bimond_field_name='bimond_phi_difference'
           case(5); bimond_field_name='bimond_phi_twin'
           case(6:8)
              write(dim_str,'(I0)')bimond_field-5
              bimond_field_name='bimond_f_twin_'//trim(dim_str)
           end select
           igrid=headl(myid,ilevel)
           do i=1,ngrid_loc
              do ind=1,twotondim
                 bimond_cell=ICELL_OF(igrid,ind)
                 select case(bimond_field)
                 case(1); pbuf((i-1)*twotondim+ind)=bimond_rho_ordinary(bimond_cell)
                 case(2); pbuf((i-1)*twotondim+ind)=bimond_rho_twin(bimond_cell)
                 case(3); pbuf((i-1)*twotondim+ind)=bimond_rho_phantom(bimond_cell)
                 case(4); pbuf((i-1)*twotondim+ind)=bimond_phi_difference(bimond_cell)
                 case(5); pbuf((i-1)*twotondim+ind)=phi(bimond_cell)-bimond_phi_difference(bimond_cell)
                 case(6:8); pbuf((i-1)*twotondim+ind)=bimond_f_twin(bimond_cell,bimond_field-5)
                 end select
              enddo
              igrid=next(igrid)
           enddo
           call hdf5_write_dataset_1d_dp(lvl_grp_id,trim(bimond_field_name), &
                pbuf,ngrid_loc*twotondim,offset_cells,ncells_total)
        enddo
     endif

     ! Modified-gravity scalar field.  scalar_gr_old is deliberately not
     ! stored: all scalar solvers synchronize it with scalar_gr after a
     ! converged solve, so the restart reader reconstructs it exactly.
     if(allocated(scalar_gr)) then
        igrid = headl(myid, ilevel)
        do i = 1, ngrid_loc
           do ind = 1, twotondim
              pbuf((i-1)*twotondim + ind) = scalar_gr(ICELL_OF(igrid,ind))
           end do
           igrid = next(igrid)
        end do
        call hdf5_write_dataset_1d_dp(lvl_grp_id, 'scalar_gr', &
             pbuf, ngrid_loc * twotondim, offset_cells, ncells_total)
     end if

     ! Write FDM psi fields if enabled
     if(use_fdm) then
        igrid = headl(myid, ilevel)
        do i = 1, ngrid_loc
           do ind = 1, twotondim
              pbuf((i-1)*twotondim + ind) = psi_re(ICELL_OF(igrid,ind))
           end do
           igrid = next(igrid)
        end do
        call hdf5_write_dataset_1d_dp(lvl_grp_id, 'psi_re', &
             pbuf, ngrid_loc * twotondim, offset_cells, ncells_total)

        igrid = headl(myid, ilevel)
        do i = 1, ngrid_loc
           do ind = 1, twotondim
              pbuf((i-1)*twotondim + ind) = psi_im(ICELL_OF(igrid,ind))
           end do
           igrid = next(igrid)
        end do
        call hdf5_write_dataset_1d_dp(lvl_grp_id, 'psi_im', &
             pbuf, ngrid_loc * twotondim, offset_cells, ncells_total)
     end if

     deallocate(pbuf)
     call hdf5_close_group(lvl_grp_id)
  end do

  deallocate(ngrid_all)

end subroutine backup_poisson_hdf5

!###########################################################################
! Particles: parallel hyperslab write
!###########################################################################
subroutine backup_part_hdf5()
  use amr_commons
  use pm_commons
  use stellar_enrichment_config, only: stellar_hdf5_state_schema_version
  use ramses_hdf5_io
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer :: i, idim, ipart, info
  integer :: npart_loc, npart_active
  integer(i8b) :: npart_total, offset_part, tmp_long
  integer, allocatable :: npart_all(:)
  real(dp), allocatable :: dbuf(:)
  integer(i8b), allocatable :: ibuf8(:)
  integer, allocatable :: ibuf(:)
  integer(HID_T) :: grp_id

  allocate(npart_all(ncpu))

  ! Gather particle counts
  npart_loc = npart
  npart_active = count(levelp(1:npartmax) > 0)
  if(npart_active /= npart_loc) then
     write(*,*) 'ERROR: active HDF5 particle count differs from npart'
     write(*,*) 'myid, active, npart=', myid, npart_active, npart_loc
     call clean_stop
  end if
#ifndef WITHOUTMPI
  call MPI_ALLGATHER(npart_loc, 1, MPI_INTEGER, npart_all, 1, MPI_INTEGER, &
       MPI_COMM_WORLD, info)
#else
  npart_all(1) = npart_loc
#endif

  npart_total = 0
  offset_part = 0
  do i = 1, ncpu
     if(i < myid) offset_part = offset_part + npart_all(i)
     npart_total = npart_total + npart_all(i)
  end do

  call hdf5_create_group('/particles', grp_id)
  call stellar_feedback_hdf5_identity(grp_id,.true.)
  call hdf5_write_attr_int8(grp_id, 'npart_total', npart_total)
  call hdf5_write_attr_int8(grp_id, 'nstar_tot', int(nstar_tot, i8b))
  call hdf5_write_attr_dp(grp_id, 'mstar_tot', mstar_tot)
  call hdf5_write_attr_dp(grp_id, 'mstar_lost', mstar_lost)
  ! Store npart_per_cpu for fast same-rank restart
  call hdf5_write_dataset_serial_int(grp_id, 'npart_per_cpu', npart_all, ncpu, myid)

  ! Pack active particles into contiguous buffers
  allocate(dbuf(npart_loc))
  allocate(ibuf8(npart_loc))
  allocate(ibuf(npart_loc))

  ! Position
  do idim = 1, ndim
     ipart = 0
     do i = 1, npartmax
        if(levelp(i) > 0) then
           ipart = ipart + 1
           dbuf(ipart) = xp(i, idim)
        end if
     end do
     block
        character(len=10) :: dstr
        write(dstr, '(I0)') idim
        call hdf5_write_dataset_1d_dp(grp_id, 'x_'//trim(dstr), &
             dbuf, npart_loc, offset_part, npart_total)
     end block
  end do

  ! Velocity
  do idim = 1, ndim
     ipart = 0
     do i = 1, npartmax
        if(levelp(i) > 0) then
           ipart = ipart + 1
           dbuf(ipart) = vp(i, idim)
        end if
     end do
     block
        character(len=10) :: dstr
        write(dstr, '(I0)') idim
        call hdf5_write_dataset_1d_dp(grp_id, 'v_'//trim(dstr), &
             dbuf, npart_loc, offset_part, npart_total)
     end block
  end do

  ! Mass
  ipart = 0
  do i = 1, npartmax
     if(levelp(i) > 0) then
        ipart = ipart + 1
        dbuf(ipart) = mp(i)
     end if
  end do
  call hdf5_write_dataset_1d_dp(grp_id, 'mass', &
       dbuf, npart_loc, offset_part, npart_total)

  ! Identity
  ipart = 0
  do i = 1, npartmax
     if(levelp(i) > 0) then
        ipart = ipart + 1
        ibuf8(ipart) = idp(i)
     end if
  end do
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
     if(.not.allocated(agn_pending_erg).or..not.allocated(agn_mechanical_pending))then
        pending_status=1
     else if(size(agn_pending_erg)<nsink.or.size(agn_mechanical_pending,1)/=4.or. &
          size(agn_mechanical_pending,2)<nsink)then
        pending_status=1
     else if(any(.not.ieee_is_finite(agn_pending_erg(1:nsink))).or. &
          any(agn_pending_erg(1:nsink)<0d0).or. &
          any(.not.ieee_is_finite(agn_mechanical_pending(:,1:nsink))).or. &
          any(agn_mechanical_pending(:,1:nsink)<0d0))then
        pending_status=1
     endif
  endif
  call MPI_Allreduce(pending_status,pending_status_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  if(pending_status_all/=0)then
     if(myid==1)write(*,*)'ERROR: invalid AGN pending state at HDF5 output'
     call clean_stop
  endif

  call hdf5_create_group('/sinks', grp_id)
  call hdf5_write_attr_int(grp_id, 'nsink', nsink)
  call hdf5_write_attr_int(grp_id, 'nindsink', nindsink)
  call hdf5_write_attr_int(grp_id, 'levelmin', levelmin)
  call hdf5_write_attr_int(grp_id, 'nlevelmax', nlevelmax)
  call hdf5_write_attr_int(grp_id, 'agn_state_schema', 2)
  call hdf5_write_attr_int(grp_id, 'agn_model', snrt_agn_model())
  call hdf5_write_attr_int(grp_id, 'agn_rt_enabled', merge(1,0,snrt_transport_selected()))
  call hdf5_write_attr_string(grp_id, 'radiation_transport', trim(radiation_transport))
  call hdf5_write_attr_int(grp_id, 'sink_stat_global_schema', 1)

  if(nsink > 0) then
     allocate(ibuf(nsink))
     ibuf(1:nsink) = idsink(1:nsink)
     call hdf5_write_dataset_serial_int(grp_id, 'idsink', ibuf, nsink, myid)
     deallocate(ibuf)

     call hdf5_write_dataset_serial_dp(grp_id, 'msink', msink, nsink, myid)

     allocate(dbuf(nsink))
     dbuf=agn_pending_erg(1:nsink)
     call hdf5_write_dataset_serial_dp(grp_id,'agn_radiation_pending_erg',dbuf,nsink,myid)
     do idim=1,4
        dbuf=agn_mechanical_pending(idim,1:nsink)
        call hdf5_write_dataset_serial_dp(grp_id,trim(pending_names(idim)),dbuf,nsink,myid)
     enddo
     ! Position
     do idim = 1, ndim
        dbuf(1:nsink) = xsink(1:nsink, idim)
        write(dstr, '(I0)') idim
        call hdf5_write_dataset_serial_dp(grp_id, 'xsink_'//trim(dstr), dbuf, nsink, myid)
     end do
     ! Velocity
     do idim = 1, ndim
        dbuf(1:nsink) = vsink(1:nsink, idim)
        write(dstr, '(I0)') idim
        call hdf5_write_dataset_serial_dp(grp_id, 'vsink_'//trim(dstr), dbuf, nsink, myid)
     end do
     ! Time
     call hdf5_write_dataset_serial_dp(grp_id, 'tsink', tsink, nsink, myid)
     ! Accretion
     dbuf(1:nsink) = dMsmbh(1:nsink)
     call hdf5_write_dataset_serial_dp(grp_id, 'dMsmbh', dbuf, nsink, myid)
     dbuf(1:nsink) = dMBH_coarse(1:nsink)
     call hdf5_write_dataset_serial_dp(grp_id, 'dMBH_coarse', dbuf, nsink, myid)
     dbuf(1:nsink) = dMEd_coarse(1:nsink)
     call hdf5_write_dataset_serial_dp(grp_id, 'dMEd_coarse', dbuf, nsink, myid)
     ! Esave
     dbuf(1:nsink) = Esave(1:nsink)
     call hdf5_write_dataset_serial_dp(grp_id, 'Esave', dbuf, nsink, myid)
     ! Gas angular momentum (jsink)
     do idim = 1, ndim
        dbuf(1:nsink) = jsink(1:nsink, idim)
        write(dstr, '(I0)') idim
        call hdf5_write_dataset_serial_dp(grp_id, 'jsink_'//trim(dstr), dbuf, nsink, myid)
     end do
     ! BH spin axis
     do idim = 1, ndim
        dbuf(1:nsink) = bhspin(1:nsink, idim)
        write(dstr, '(I0)') idim
        call hdf5_write_dataset_serial_dp(grp_id, 'bhspin_'//trim(dstr), dbuf, nsink, myid)
     end do
     ! BH spin magnitude
     dbuf(1:nsink) = spinmag(1:nsink)
     call hdf5_write_dataset_serial_dp(grp_id, 'spinmag', dbuf, nsink, myid)
     ! BH efficiency
     dbuf(1:nsink) = eps_sink(1:nsink)
     call hdf5_write_dataset_serial_dp(grp_id, 'eps_sink', dbuf, nsink, myid)
     ! Unlike xsink, cloud statistics are rank-local. Save their global sum;
     ! writing rank 0 alone biases the first post-restart BH/source position.
     allocate(stat_global(nsink))
     do idim = 1, ndim*2+1
        do ilevel = levelmin, nlevelmax
           dbuf(1:nsink) = sink_stat(1:nsink, ilevel, idim)
           call MPI_Allreduce(dbuf,stat_global,nsink,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
           write(dstr, '(I0,"_",I0)') idim, ilevel
           call hdf5_write_dataset_serial_dp(grp_id, 'sink_stat_'//trim(dstr), stat_global, nsink, myid)
        end do
     end do
     deallocate(stat_global)
     deallocate(dbuf)
  end if

  call hdf5_close_group(grp_id)

end subroutine backup_sink_hdf5

#endif
