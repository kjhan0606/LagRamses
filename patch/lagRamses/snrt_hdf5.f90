! Radiation follows the same file grid ordering as the HDF5 hydro payload.
! RAMSES memory cell identifiers are reconstructed, never serialized here.
module snrt_hdf5
  use dust_composition_optics, only: d03_band_sha256
  use dust_iron_optics, only: fe_band_sha256
  use amr_commons
  use ramses_hdf5_io
  use snrt_state, only: primary_width=>snrt_checkpoint_cell_width, snrt_ndirection, &
       primary_pack=>snrt_state_pack_cell, primary_restore=>snrt_state_restore_cell, &
       snrt_checkpoint_number_width, snrt_state_clear_cell,snrt_state_is_moment,snrt_ngroups
  use snrt_agn_efficiency, only: snrt_transport_selected
  use snrt_stellar_source, only: stellar_sed_enabled, stellar_sed_identity
  use snrt_spectral_contract, only: snrt_spectral_contract_source_sha256, &
       snrt_spectral_contract_source_commit_binding, snrt_spectral_contract_approval_id, &
       snrt_spectral_contract_layout_only, &
       snrt_spectral_contract_group_edges_sha256, snrt_spectral_contract_status, &
       snrt_group_set_id, &
       snrt_spectral_contract_fraction_semantics,snrt_band_enabled,snrt_band_model,snrt_band_kind, &
       snrt_d03_band_enabled,snrt_chimes_band_enabled,snrt_chimes_bank_sha256, &
       snrt_chimes_cold_enabled,snrt_chimes_molecular_sha256, &
       snrt_chimes_transition_enabled,snrt_chimes_atomization_sha256, &
       snrt_spectral_contract_diagnostic_allowed, &
       snrt_spectral_candidate_25g_diagnostic_checkpoint_requested
  use snrt_thermochemistry, only: snrt_secondary_loaded_manifest_sha256
#ifdef DUST_LIVE
  use snrt_dust_contract
  use snrt_dust_live, only: snrt_dust_live_pack, snrt_dust_live_restore,snrt_dust_live_validate_payload
#endif
#include "amr_index.h"
  implicit none
  private
  ! Bound temporary checkpoint I/O to 64 AMR grids per rank.
  integer, parameter :: snrt_hdf5_grid_chunk=64,compact_moment_version_offset=4000
  integer :: snrt_checkpoint_cell_width=primary_width
  integer :: snrt_checkpoint_file_width=primary_width
  integer, allocatable :: retained_moment_fields(:)
  logical :: legacy_number_only=.false.
  public :: snrt_hdf5_write, snrt_hdf5_read
contains
  subroutine set_file_cell_layout(compact)
    logical,intent(in)::compact
    integer::nm,nir,group,i,first,out
    if(allocated(retained_moment_fields))deallocate(retained_moment_fields)
    snrt_checkpoint_file_width=snrt_checkpoint_cell_width
    if(.not.compact)return

    nm=(snrt_moment_order+1)**2
    nir=(snrt_checkpoint_cell_width-primary_width)/snrt_ndirection
    call require_ok(merge(0,1,nm>0.and.nm<=snrt_ndirection))
    snrt_checkpoint_file_width=4+nm*(2*snrt_ngroups+nir)
    allocate(retained_moment_fields(snrt_checkpoint_file_width))
    retained_moment_fields(1:4)=[1,2,3,4]
    ! Primary endpoint weights (or N/E) are laid out as (moment,group).
    do group=0,2*snrt_ngroups-1
       first=4+group*snrt_ndirection
       out=4+group*nm
       retained_moment_fields(out+1:out+nm)=[(first+i,i=1,nm)]
    end do
    ! IR is laid out as (band,moment), so its retained fields are contiguous.
    out=4+2*snrt_ngroups*nm
    retained_moment_fields(out+1:)=[(primary_width+i,i=1,nir*nm)]
  end subroutine

  subroutine snrt_state_pack_cell(icell,file_payload,ierr)
    integer, intent(in) :: icell
    real(dp), intent(out) :: file_payload(:)
    integer, intent(out) :: ierr
    real(dp) :: payload(snrt_checkpoint_cell_width)
    call primary_pack(icell,payload(1:primary_width),ierr)
    if(ierr/=0)return
#ifdef DUST_LIVE
    if(snrt_checkpoint_cell_width>primary_width) &
         call snrt_dust_live_pack(icell,payload(primary_width+1:),ierr)
    if(ierr/=0)return
#endif
    if(allocated(retained_moment_fields))then
       file_payload=payload(retained_moment_fields)
    else
       file_payload=payload
    end if
  end subroutine

  subroutine snrt_state_restore_cell(icell,file_payload,ierr,validate_only)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    integer, intent(in) :: icell
    real(dp), intent(in) :: file_payload(:)
    integer, intent(out) :: ierr
    logical, intent(in) :: validate_only
    logical :: trusted_moment
    real(dp) :: payload(snrt_checkpoint_cell_width)
#ifdef DUST_LIVE
    real(dp) :: saved_ir(snrt_checkpoint_cell_width-primary_width)
#endif
    integer, parameter :: old_primary_width=primary_width-snrt_checkpoint_number_width
    ! File strides remain in the declared disk layout. Insert zero correction
    ! between old primary photons and IR, never reinterpret IR as a shift.
    ierr=10
    if(size(file_payload)/=snrt_checkpoint_file_width)return
    payload=0.0_dp
    if(legacy_number_only)then
       payload(1:old_primary_width)=file_payload(1:old_primary_width)
       payload(primary_width+1:)=file_payload(old_primary_width+1:)
    else if(allocated(retained_moment_fields))then
       payload(retained_moment_fields)=file_payload
    else
       payload=file_payload
    end if
    if(any(.not.ieee_is_finite(payload)))return
    if(payload(1)==0.and.any(payload/=0))return
    ! The private reader makes a complete validation pass over the immutable
    ! checkpoint before any rank publishes. On its second pass, use the
    ! existing prevalidated M_N path for these identical payloads. This
    ! avoids solving the angular closure again for every primary and IR band.
    ! Non-moment receivers retain their existing validation and conversion.
    trusted_moment=.not.validate_only.and.snrt_state_is_moment()
    if(.not.trusted_moment)then
       call primary_restore(icell,payload(1:primary_width),ierr,validate_only=.true.)
       if(ierr/=0)return
#ifdef DUST_LIVE
       ! Prepare/validate the IR contract before a primary cell can be published.
       ! Packing may reserve storage, but preserves every existing IR value.
       if(snrt_checkpoint_cell_width>primary_width)then
          call snrt_dust_live_validate_payload(payload(primary_width+1:),ierr)
          if(ierr/=0)return
          call snrt_dust_live_pack(icell,saved_ir,ierr)
          if(ierr/=0)return
       end if
#endif
    endif
    if(validate_only)return
    call primary_restore(icell,payload(1:primary_width),ierr,prevalidated=trusted_moment)
    if(ierr/=0)return
    if(payload(1)==0.0_dp)call snrt_state_clear_cell(icell)
#ifdef DUST_LIVE
    if(snrt_checkpoint_cell_width>primary_width) &
         call snrt_dust_live_restore(icell,payload(primary_width+1:),ierr,prevalidated=trusted_moment)
#endif
  end subroutine

  subroutine require_ok(status)
    integer, intent(in) :: status
    integer :: global_status, info
    include 'mpif.h'
    call MPI_Allreduce(status,global_status,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(global_status/=0.or.info/=0)then
       if(myid==1)write(*,*) 'ERROR: SNRT HDF5 radiation checkpoint rejected ',global_status
       call MPI_Abort(MPI_COMM_WORLD,10,info)
    end if
  end subroutine

  subroutine snrt_hdf5_stream_open_write(grp,name,total,dset,dspace,plist)
    integer(HID_T), intent(in) :: grp
    character(len=*), intent(in) :: name
    integer(i8b), intent(in) :: total
    integer(HID_T), intent(out) :: dset,dspace,plist
    integer(HSIZE_T) :: gdims(1)
    integer :: status
    gdims(1)=int(total,HSIZE_T)
    call h5screate_simple_f(1,gdims,dspace,status)
    call require_ok(abs(status))
    call h5dcreate_f(grp,trim(name),H5T_NATIVE_DOUBLE,dspace,dset,status)
    call require_ok(abs(status))
    call h5pcreate_f(H5P_DATASET_XFER_F,plist,status)
    call require_ok(abs(status))
    ! Each rank writes a disjoint, rank-local hyperslab.  Local chunk counts
    ! may differ (including zero), so the data transfer itself must be
    ! independent; collective metadata creation above remains collective.
    call h5pset_dxpl_mpio_f(plist,H5FD_MPIO_INDEPENDENT_F,status)
    call require_ok(abs(status))
  end subroutine

  subroutine snrt_hdf5_stream_open_read(grp,name,total,dset,dspace,plist)
    integer(HID_T), intent(in) :: grp
    character(len=*), intent(in) :: name
    integer(i8b), intent(in) :: total
    integer(HID_T), intent(out) :: dset,dspace,plist
    integer(HSIZE_T) :: dims(1),maxdims(1)
    integer :: status,rank
    dims=0
    maxdims=0
    rank=0
    call h5dopen_f(grp,trim(name),dset,status)
    call require_ok(abs(status))
    call h5dget_space_f(dset,dspace,status)
    call require_ok(abs(status))
    call h5sget_simple_extent_ndims_f(dspace,rank,status)
    call require_ok(merge(0,1,status==0))
    call require_ok(merge(0,1,rank==1))
    call h5sget_simple_extent_dims_f(dspace,dims,maxdims,status)
    call require_ok(merge(0,1,status==1))
    call require_ok(merge(0,1,dims(1)==int(total,HSIZE_T)))
    call h5pcreate_f(H5P_DATASET_XFER_F,plist,status)
    call require_ok(abs(status))
    ! Rank-local restart slabs can differ in size or be empty.  Keep dataset
    ! metadata operations collective, but make the disjoint data reads
    ! independent to preserve MPI collective ordering across ranks.
    call h5pset_dxpl_mpio_f(plist,H5FD_MPIO_INDEPENDENT_F,status)
    call require_ok(abs(status))
  end subroutine

  subroutine snrt_hdf5_stream_write_slice(dset,dspace,plist,data,nvalues,offset,total)
    integer(HID_T), intent(in) :: dset,dspace,plist
    real(dp), intent(in) :: data(:)
    integer, intent(in) :: nvalues
    integer(i8b), intent(in) :: offset,total
    integer(HID_T) :: mspace
    integer(HSIZE_T) :: mdims(1),moffset(1),foffset(1),count(1)
    integer :: status,local_status
    local_status=0
    if(nvalues<0.or.nvalues>size(data))local_status=1
    if(offset<0_i8b)local_status=1
    if(nvalues>0.and.local_status==0)then
       if(offset>total)then
          local_status=1
       else if(int(nvalues,i8b)>total-offset)then
          local_status=1
       end if
    end if
    call require_ok(local_status)
    local_status=0
    if(nvalues>0)then
       mdims(1)=size(data)
       call h5screate_simple_f(1,mdims,mspace,status)
       local_status=abs(status)
    end if
    call require_ok(local_status)
    local_status=0
    if(nvalues>0)then
       moffset(1)=0
       foffset(1)=int(offset,HSIZE_T)
       count(1)=int(nvalues,HSIZE_T)
       call h5sselect_hyperslab_f(mspace,H5S_SELECT_SET_F,moffset,count,status)
       local_status=abs(status)
       if(local_status==0)then
          call h5sselect_hyperslab_f(dspace,H5S_SELECT_SET_F,foffset,count,status)
          local_status=abs(status)
       end if
    end if
    call require_ok(local_status)
    local_status=0
    if(nvalues>0)then
       call h5dwrite_f(dset,H5T_NATIVE_DOUBLE,data,mdims,status, &
            mem_space_id=mspace,file_space_id=dspace,xfer_prp=plist)
       local_status=abs(status)
    end if
    call require_ok(local_status)
    local_status=0
    if(nvalues>0)then
       call h5sclose_f(mspace,status)
       local_status=abs(status)
    end if
    ! Empty ranks execute the same five status reductions per chunk as ranks
    ! transferring data, preserving MPI collective order across the level.
    call require_ok(local_status)
  end subroutine

  subroutine snrt_hdf5_stream_read_slice(dset,dspace,plist,data,nvalues,offset,total)
    integer(HID_T), intent(in) :: dset,dspace,plist
    real(dp), intent(out) :: data(:)
    integer, intent(in) :: nvalues
    integer(i8b), intent(in) :: offset,total
    integer(HID_T) :: mspace
    integer(HSIZE_T) :: mdims(1),moffset(1),foffset(1),count(1)
    integer :: status,local_status
    local_status=0
    if(nvalues<0.or.nvalues>size(data))local_status=1
    if(offset<0_i8b)local_status=1
    if(nvalues>0.and.local_status==0)then
       if(offset>total)then
          local_status=1
       else if(int(nvalues,i8b)>total-offset)then
          local_status=1
       end if
    end if
    call require_ok(local_status)
    local_status=0
    if(nvalues>0)then
       mdims(1)=size(data)
       call h5screate_simple_f(1,mdims,mspace,status)
       local_status=abs(status)
    end if
    call require_ok(local_status)
    local_status=0
    if(nvalues>0)then
       moffset(1)=0
       foffset(1)=int(offset,HSIZE_T)
       count(1)=int(nvalues,HSIZE_T)
       call h5sselect_hyperslab_f(mspace,H5S_SELECT_SET_F,moffset,count,status)
       local_status=abs(status)
       if(local_status==0)then
          call h5sselect_hyperslab_f(dspace,H5S_SELECT_SET_F,foffset,count,status)
          local_status=abs(status)
       end if
    end if
    call require_ok(local_status)
    local_status=0
    if(nvalues>0)then
       call h5dread_f(dset,H5T_NATIVE_DOUBLE,data,mdims,status, &
            mem_space_id=mspace,file_space_id=dspace,xfer_prp=plist)
       local_status=abs(status)
    end if
    call require_ok(local_status)
    local_status=0
    if(nvalues>0)then
       call h5sclose_f(mspace,status)
       local_status=abs(status)
    end if
    ! Empty ranks execute the same five status reductions per chunk as ranks
    ! transferring data, preserving MPI collective order across the level.
    call require_ok(local_status)
  end subroutine

  subroutine snrt_hdf5_stream_close(dset,dspace,plist)
    integer(HID_T), intent(in) :: dset,dspace,plist
    integer :: status
    call h5pclose_f(plist,status)
    call require_ok(abs(status))
    call h5dclose_f(dset,status)
    call require_ok(abs(status))
    call h5sclose_f(dspace,status)
    call require_ok(abs(status))
  end subroutine

  subroutine identity(grp,writing)
    integer(HID_T), intent(in) :: grp
    logical, intent(in) :: writing
    character(len=128) :: values(8), loaded,primary_units,ir_units
    character(len=20) :: names(8)
    integer :: k,status,width,version,file_version,stellar_switch,count
    logical :: exists
    real(dp),allocatable :: stellar_values(:),saved_stellar(:)
#ifdef DUST_LIVE
    real(dp), allocatable :: dust_values(:), saved_dust(:)
#endif
    snrt_checkpoint_cell_width=primary_width
    version=1
#ifdef DUST_LIVE
    if(snrt_dust_contract_version>=3)then
       snrt_checkpoint_cell_width=primary_width+snrt_dust_contract_number_ir*snrt_ndirection
       version=2
    end if
#endif
    ! An older executable must not accept a checkpoint whose future stellar
    ! photons it cannot reproduce. Formats 3/4 add the live stellar source
    ! identity to primary-only / primary+IR formats 1/2 respectively.
    if(stellar_sed_enabled)version=version+2
    ! Formats 5..8 add primary energy correction to formats 1..4. Source,
    ! dust and stellar identities remain mandatory for legacy migration.
    version=version+4
    ! Spectral closure gets a disjoint identity, not additional cell state.
    ! No migration from a fixed-SED run merely by changing an environment flag.
    version=version+8*snrt_band_kind()
    primary_units='photon CODE density * eV per direction'
    ir_units='erg/cm3 per normalized direction'
    if(snrt_state_is_moment())then
       version=version+1000
       primary_units='photon CODE density * eV real SH moments (actual energy)'
       if(snrt_band_enabled())primary_units='photon CODE density real SH endpoint weights A/B'
       ir_units='erg/cm3 real SH moments'
    endif
    ! Keep stellar-only checkpoints distinct from source-bound pilot runs.
    if(snrt_spectral_contract_layout_only)version=version+2000
    legacy_number_only=.false.
    names=[character(len=20)::'source_sha256','source_commit','approval','edges_sha256', &
         'spectral_status','fraction_semantics','secondary_manifest','group_set_id']
    values=[character(len=128)::snrt_spectral_contract_source_sha256, &
         snrt_spectral_contract_source_commit_binding,snrt_spectral_contract_approval_id, &
         snrt_spectral_contract_group_edges_sha256,snrt_spectral_contract_status, &
         snrt_spectral_contract_fraction_semantics,snrt_secondary_loaded_manifest_sha256, &
         snrt_group_set_id]
    if(writing)then
       call hdf5_write_attr_int(grp,'cell_width',snrt_checkpoint_file_width)
       if(allocated(retained_moment_fields))version=version+compact_moment_version_offset
       call hdf5_write_attr_int(grp,'format_version',version)
       if(snrt_state_is_moment())then
          call hdf5_write_attr_string(grp,'transport_model','compact_mn_mc15_v1')
          call hdf5_write_attr_int(grp,'moment_order',snrt_moment_order)
          call hdf5_write_attr_int(grp,'moment_mu',16)
          call hdf5_write_attr_int(grp,'moment_phi',24)
          if(snrt_band_enabled())then
             call hdf5_write_attr_string(grp,'primary_energy_encoding','native_endpoint_weights')
             call hdf5_write_attr_string(grp,'spectral_angular_closure','bounded_two_measure_mn_v1')
          else
             call hdf5_write_attr_string(grp,'primary_energy_encoding','actual_moments')
          endif
       endif
       if(snrt_band_enabled())call hdf5_write_attr_string(grp,'band_model',snrt_band_model)
       if(snrt_d03_band_enabled())call hdf5_write_attr_string(grp,'d03_node_sha256',d03_band_sha256)
       if(snrt_band_kind()==4)call hdf5_write_attr_string(grp,'fe_node_sha256',fe_band_sha256)
       if(snrt_chimes_band_enabled())call hdf5_write_attr_string(grp,'chimes_bank_sha256',snrt_chimes_bank_sha256)
       if(snrt_chimes_cold_enabled())call hdf5_write_attr_string(grp,'chimes_molecular_sha256',snrt_chimes_molecular_sha256)
       if(snrt_chimes_transition_enabled())call hdf5_write_attr_string(grp,'chimes_atomization_sha256', &
            snrt_chimes_atomization_sha256)
       call hdf5_write_attr_string(grp,'primary_shift_units',trim(primary_units))
       if(snrt_checkpoint_cell_width>primary_width) &
            call hdf5_write_attr_string(grp,'ir_energy_units',trim(ir_units))
    else
       call hdf5_read_attr_int_checked(grp,'format_version',file_version,status)
       call require_ok(status)
       call require_ok(merge(0,1,file_version==version.or. &
            (file_version==version+compact_moment_version_offset.and.snrt_state_is_moment()).or. &
            (file_version==version-4.and..not.snrt_band_enabled().and..not.snrt_state_is_moment())))
       call set_file_cell_layout(file_version==version+compact_moment_version_offset)
       legacy_number_only=file_version==version-4.and..not.snrt_band_enabled().and..not.snrt_state_is_moment()
       if(snrt_state_is_moment())then
          call hdf5_read_attr_string_checked(grp,'transport_model',loaded,status)
          call require_ok(status)
          call require_ok(merge(0,1,trim(loaded)=='compact_mn_mc15_v1'))
          call hdf5_read_attr_int_checked(grp,'moment_order',count,status)
          call require_ok(status);call require_ok(merge(0,1,count==snrt_moment_order))
          call hdf5_read_attr_int_checked(grp,'moment_mu',count,status)
          call require_ok(status);call require_ok(merge(0,1,count==16))
          call hdf5_read_attr_int_checked(grp,'moment_phi',count,status)
          call require_ok(status);call require_ok(merge(0,1,count==24))
          call hdf5_read_attr_string_checked(grp,'primary_energy_encoding',loaded,status)
          call require_ok(status)
          if(snrt_band_enabled())then
             call require_ok(merge(0,1,trim(loaded)=='native_endpoint_weights'))
             call hdf5_read_attr_string_checked(grp,'spectral_angular_closure',loaded,status)
             call require_ok(status);call require_ok(merge(0,1,trim(loaded)=='bounded_two_measure_mn_v1'))
          else
             call require_ok(merge(0,1,trim(loaded)=='actual_moments'))
          endif
          if(snrt_checkpoint_cell_width>primary_width)then
             call hdf5_read_attr_string_checked(grp,'ir_energy_units',loaded,status)
             call require_ok(status);call require_ok(merge(0,1,trim(loaded)==trim(ir_units)))
          endif
       endif
       if(snrt_band_enabled())then
          call hdf5_read_attr_string_checked(grp,'band_model',loaded,status)
          call require_ok(status)
          call require_ok(merge(0,1,trim(loaded)==snrt_band_model))
          if(snrt_d03_band_enabled())then
             call hdf5_read_attr_string_checked(grp,'d03_node_sha256',loaded,status)
             call require_ok(status)
             call require_ok(merge(0,1,trim(loaded)==d03_band_sha256))
          endif
          if(snrt_band_kind()==4)then
             call hdf5_read_attr_string_checked(grp,'fe_node_sha256',loaded,status)
             call require_ok(status)
             call require_ok(merge(0,1,trim(loaded)==fe_band_sha256))
          endif
          if(snrt_chimes_band_enabled())then
             call hdf5_read_attr_string_checked(grp,'chimes_bank_sha256',loaded,status)
             call require_ok(status)
             call require_ok(merge(0,1,trim(loaded)==snrt_chimes_bank_sha256))
          endif
          if(snrt_chimes_cold_enabled())then
             call hdf5_read_attr_string_checked(grp,'chimes_molecular_sha256',loaded,status)
             call require_ok(status)
             call require_ok(merge(0,1,trim(loaded)==snrt_chimes_molecular_sha256))
          endif
          if(snrt_chimes_transition_enabled())then
             call hdf5_read_attr_string_checked(grp,'chimes_atomization_sha256',loaded,status)
             call require_ok(status)
             call require_ok(merge(0,1,trim(loaded)==snrt_chimes_atomization_sha256))
          endif
       endif
       if(legacy_number_only)snrt_checkpoint_file_width=snrt_checkpoint_cell_width-snrt_checkpoint_number_width
       call hdf5_read_attr_int_checked(grp,'cell_width',width,status)
       call require_ok(status)
       call require_ok(merge(0,1,width==snrt_checkpoint_file_width))
       if(.not.legacy_number_only)then
          call hdf5_read_attr_string_checked(grp,'primary_shift_units',loaded,status)
          call require_ok(status)
          call require_ok(merge(0,1,trim(loaded)==trim(primary_units)))
       end if
    end if
    do k=1,size(names)
       if(writing)then
          call hdf5_write_attr_string(grp,trim(names(k)),trim(values(k)))
       else
          if(trim(names(k))=='group_set_id')then
             call h5aexists_f(grp,trim(names(k)),exists,status)
             call require_ok(abs(status))
             if(.not.exists.and.trim(snrt_group_set_id)=='snrt_agn9_v1')then
                loaded='snrt_agn9_v1'
             else
                call hdf5_read_attr_string_checked(grp,trim(names(k)),loaded,status)
                call require_ok(status)
             endif
          else
             call hdf5_read_attr_string_checked(grp,trim(names(k)),loaded,status)
             call require_ok(status)
          endif
          call require_ok(merge(0,1,trim(loaded)==trim(values(k))))
       end if
    end do
    ! Persist the actual age/Z photon table, not just its pathname. Disabled
    ! legacy checkpoints remain readable, but cannot acquire a new source
    ! on restart without an explicit migration of the scientific model.
    stellar_switch=merge(1,0,stellar_sed_enabled)
    if(writing)then
       call hdf5_write_attr_int(grp,'stellar_sed_enabled',stellar_switch)
    else
       call h5aexists_f(grp,'stellar_sed_enabled',exists,status)
       call require_ok(abs(status))
       width=0
       if(exists)then
          call hdf5_read_attr_int_checked(grp,'stellar_sed_enabled',width,status)
          call require_ok(status)
       endif
       call require_ok(merge(0,1,width==stellar_switch))
    endif
    if(stellar_sed_enabled)then
       call stellar_sed_identity(stellar_values)
       if(writing)then
          count=0
          if(myid==1)count=size(stellar_values)
          call hdf5_write_dataset_1d_dp(grp,'stellar_sed_values',stellar_values,count, &
               0_i8b,int(size(stellar_values),i8b))
       else
          allocate(saved_stellar(size(stellar_values)))
          call hdf5_read_dataset_1d_dp_checked(grp,'stellar_sed_values',saved_stellar,size(saved_stellar), &
               0_i8b,int(size(saved_stellar),i8b),status)
          call require_ok(status)
          call require_ok(merge(0,1,all(saved_stellar==stellar_values)))
       endif
    endif
#ifdef DUST_LIVE
    ! Bind the actual opacity/thermal values as well as the field map. A
    ! changed constant heat capacity would reinterpret the saved dust energy.
    dust_values=[real(snrt_dust_contract_version,dp), &
         real(snrt_dust_contract_number_groups,dp),real(snrt_dust_contract_number_temperature,dp), &
         snrt_dust_contract_mass_per_h_g,snrt_dust_contract_heat_capacity_per_h_erg_k, &
         snrt_dust_contract_group_edges_ev,snrt_dust_contract_absorption_per_h_cm2, &
         snrt_dust_contract_absorption_mean_energy_ev,snrt_dust_contract_temperature_k, &
         snrt_dust_contract_emitted_power_per_h_erg_s]
    ! Keep the v2 attribute unchanged. Version 3 additionally binds the IR
    ! quadrature, so a restart cannot reinterpret radiation with new opacity.
    if (snrt_dust_contract_version >= 3) dust_values=[dust_values, &
         real(snrt_dust_contract_number_ir,dp),snrt_dust_contract_ir_background_k, &
         snrt_dust_contract_ir_energy_ev,snrt_dust_contract_ir_weight_ev, &
         snrt_dust_contract_ir_absorption_per_h_cm2]
    ! Bind U(T) itself; metadata alone must not reinterpret saved material energy.
    if (snrt_dust_contract_version >= 4) dust_values=[dust_values, &
         snrt_dust_contract_internal_energy_per_h_erg]
    ! Absorption-only identities remain byte-identical. The extra extent and
    ! model marker reject switching scattering on/off or changing sigma at restart.
    if (snrt_dust_contract_scattering_enabled) dust_values=[dust_values, &
         5.0_dp,1.0_dp,snrt_dust_contract_scattering_per_h_cm2]
    if (snrt_dust_contract_exchange_enabled) dust_values=[dust_values, &
         6.0_dp,3.0_dp,snrt_dust_contract_collision_area_per_h,snrt_dust_contract_accommodation]
    if(writing)then
       call hdf5_write_attr_1d_dp(grp,'dust_contract_values',dust_values,size(dust_values))
    else
       allocate(saved_dust(size(dust_values)))
       call hdf5_read_attr_1d_dp_checked(grp,'dust_contract_values',saved_dust,size(saved_dust),status)
       call require_ok(status)
       call require_ok(merge(0,1,all(saved_dust==dust_values)))
    end if
#endif
  end subroutine

  subroutine snrt_hdf5_write()
    integer :: lev,grid,i,ind,nlocal,status,err,info,counts(ncpu),base,pass
    integer :: local_chunks,max_chunks,chunk,first_grid,chunk_grids,nvalues,stride
    integer(i8b) :: total,offset,slice_offset
    integer(HID_T) :: grp,dset,dspace,plist
    character(len=32) :: name
    real(dp), allocatable :: buffer(:)
    logical :: candidate_checkpoint
    include 'mpif.h'
    candidate_checkpoint=.false.
    if(trim(snrt_group_set_id)=='snrt_agn25_joint_diag_20261102_v1') &
         candidate_checkpoint=snrt_spectral_contract_diagnostic_allowed.and. &
         snrt_spectral_candidate_25g_diagnostic_checkpoint_requested()
    if((snrt_spectral_contract_diagnostic_allowed.or. &
         trim(snrt_group_set_id)=='snrt_agn25_joint_diag_20261102_v1').and. &
         .not.candidate_checkpoint)error stop &
         'restricted SNRT candidate fixture forbids HDF5 checkpoint writes'
    if(.not.snrt_transport_selected())return
    snrt_checkpoint_cell_width=primary_width
#ifdef DUST_LIVE
    if(snrt_dust_contract_version>=3) &
         snrt_checkpoint_cell_width=primary_width+snrt_dust_contract_number_ir*snrt_ndirection
#endif
    call set_file_cell_layout(snrt_state_is_moment())
    ! Reject invalid radiation anywhere before publishing even the SNRT header.
    do pass=1,2
    if(pass==2)then
       call hdf5_create_group('/snrt',grp)
       call identity(grp,.true.)
    end if
    do lev=1,nlevelmax
       nlocal=numbl(myid,lev)
       call MPI_Allgather(nlocal,1,MPI_INTEGER,counts,1,MPI_INTEGER,MPI_COMM_WORLD,info)
       call require_ok(abs(info))
       call require_ok(merge(0,1,all(counts>=0)))
       total=sum(int(counts,i8b))*twotondim*snrt_checkpoint_file_width
       if(total==0)cycle
       offset=sum(int(counts(1:myid-1),i8b))*twotondim*snrt_checkpoint_file_width
       stride=twotondim*snrt_checkpoint_file_width
       local_chunks=(nlocal+snrt_hdf5_grid_chunk-1)/snrt_hdf5_grid_chunk
       call MPI_Allreduce(local_chunks,max_chunks,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
       call require_ok(abs(info))
       allocate(buffer(max(1,min(snrt_hdf5_grid_chunk,nlocal)*stride)))
       write(name,'("level_",I0)')lev
       if(pass==2)call snrt_hdf5_stream_open_write(grp,trim(name),total,dset,dspace,plist)
       grid=headl(myid,lev)
       status=0
       do chunk=0,max_chunks-1
          first_grid=chunk*snrt_hdf5_grid_chunk
          chunk_grids=max(0,min(snrt_hdf5_grid_chunk,nlocal-first_grid))
          nvalues=chunk_grids*stride
          status=0
          do i=1,chunk_grids
             if(grid<1.or.grid>size(next))then
                status=1
                exit
             end if
             do ind=1,twotondim
                base=((i-1)*twotondim+ind-1)*snrt_checkpoint_file_width
                call snrt_state_pack_cell(ICELL_OF(grid,ind), &
                     buffer(base+1:base+snrt_checkpoint_file_width),err)
                status=max(status,err)
             end do
             grid=next(grid)
          end do
          call require_ok(status)
          if(pass==2)then
             slice_offset=offset+int(first_grid,i8b)*stride
             call snrt_hdf5_stream_write_slice(dset,dspace,plist,buffer,nvalues,slice_offset,total)
          end if
       end do
       if(grid/=0)status=max(status,1)
       call require_ok(status)
       if(pass==2)call snrt_hdf5_stream_close(dset,dspace,plist)
       deallocate(buffer)
    end do
    end do
    call hdf5_close_group(grp)
  end subroutine

  subroutine snrt_hdf5_read()
    integer :: lev,grid,ind,i,nlocal,status,err,info,counts(ncpu),base,fidx,first,count,pass,handled,last_fidx
    integer :: local_chunks,max_chunks,chunk,first_grid,chunk_grids,nvalues,stride
    integer :: scan,scanned,span_start,span_end
    integer(i8b) :: total,offset,total_grids,slice_offset
    integer(HID_T) :: grp,dset,dspace,plist
    character(len=32) :: name
    real(dp), allocatable :: buffer(:)
    logical :: candidate_checkpoint
    include 'mpif.h'
    candidate_checkpoint=.false.
    if(trim(snrt_group_set_id)=='snrt_agn25_joint_diag_20261102_v1') &
         candidate_checkpoint=snrt_spectral_candidate_25g_diagnostic_checkpoint_requested()
    if((snrt_spectral_contract_diagnostic_allowed.or. &
         trim(snrt_group_set_id)=='snrt_agn25_joint_diag_20261102_v1').and. &
         .not.candidate_checkpoint)error stop &
         'restricted SNRT candidate fixture forbids HDF5 checkpoint reads'
    if(.not.snrt_transport_selected())return
    call h5gopen_f(hdf5_file_id,'/snrt',grp,status)
    call require_ok(abs(status))
    call identity(grp,.false.)
    ! First stream the complete checkpoint through validation on every rank.
    ! Only the second pass publishes cells, so even corruption in a later
    ! chunk/level cannot leave an earlier cell partially restored.
    do pass=1,2
    do lev=1,nlevelmax
       nlocal=numbl(myid,lev)
       if(varcpu_restart)then
          total_grids=int(varcpu_ngrid_file(lev),i8b)
          offset=0_i8b
       else
          call MPI_Allgather(nlocal,1,MPI_INTEGER,counts,1,MPI_INTEGER,MPI_COMM_WORLD,info)
          call require_ok(abs(info))
          total_grids=sum(int(counts,i8b))
          offset=sum(int(counts(1:myid-1),i8b))
       end if
       call require_ok(merge(0,1,total_grids>=0.and.nlocal>=0.and.int(nlocal,i8b)<=total_grids))
       if(total_grids==0)then
          call require_ok(merge(0,1,nlocal==0.and.headl(myid,lev)==0))
          cycle
       end if
       total=total_grids*twotondim*snrt_checkpoint_file_width
       write(name,'("level_",I0)')lev
       grid=headl(myid,lev)
       handled=0
       last_fidx=0
       if(varcpu_restart)then
          ! The AMR reader links each rank's grids in ascending file order.
          ! Open once per level/pass. In each global window read only the
          ! local span; ranks without grids in the window do no data I/O.
          stride=twotondim*snrt_checkpoint_file_width
          allocate(buffer(max(1,int(min(int(snrt_hdf5_grid_chunk,i8b),total_grids))*stride)))
          call snrt_hdf5_stream_open_read(grp,trim(name),total,dset,dspace,plist)
          first=0
          do while(int(first,i8b)<total_grids)
             count=int(min(int(snrt_hdf5_grid_chunk,i8b),total_grids-int(first,i8b)))
             scan=grid
             scanned=0
             span_start=0
             span_end=last_fidx
             status=0
             do while(scan>0)
                if(scan>size(varcpu_grid_file_idx).or.scan>size(next).or.handled+scanned>=nlocal)then
                   status=1
                   exit
                end if
                fidx=varcpu_grid_file_idx(scan)
                if(fidx>first+count)exit
                if(fidx<=first.or.fidx<=span_end)then
                   status=1
                   exit
                end if
                if(scanned==0)span_start=fidx
                span_end=fidx
                scan=next(scan)
                scanned=scanned+1
             end do
             call require_ok(status)
             nvalues=0
             slice_offset=0_i8b
             if(scanned>0)then
                nvalues=(span_end-span_start+1)*stride
                slice_offset=int(span_start-1,i8b)*stride
             end if
             call snrt_hdf5_stream_read_slice(dset,dspace,plist,buffer,nvalues,slice_offset,total)
             do i=1,scanned
                base=(varcpu_grid_file_idx(grid)-span_start)*stride
                do ind=1,twotondim
                   call snrt_state_restore_cell(ICELL_OF(grid,ind), &
                        buffer(base+1:base+snrt_checkpoint_file_width),err,validate_only=pass==1)
                   status=max(status,err)
                   base=base+snrt_checkpoint_file_width
                end do
                grid=next(grid)
             end do
             call require_ok(status)
             last_fidx=span_end
             handled=handled+scanned
             first=first+count
          end do
          call require_ok(merge(0,1,handled==nlocal.and.grid==0))
          call snrt_hdf5_stream_close(dset,dspace,plist)
          deallocate(buffer)
       else
          stride=twotondim*snrt_checkpoint_file_width
          local_chunks=(nlocal+snrt_hdf5_grid_chunk-1)/snrt_hdf5_grid_chunk
          call MPI_Allreduce(local_chunks,max_chunks,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
          call require_ok(abs(info))
          allocate(buffer(max(1,min(snrt_hdf5_grid_chunk,nlocal)*stride)))
          call snrt_hdf5_stream_open_read(grp,trim(name),total,dset,dspace,plist)
          status=0
          do chunk=0,max_chunks-1
             first_grid=chunk*snrt_hdf5_grid_chunk
             chunk_grids=max(0,min(snrt_hdf5_grid_chunk,nlocal-first_grid))
             nvalues=chunk_grids*stride
             slice_offset=(offset+int(first_grid,i8b))*stride
             call snrt_hdf5_stream_read_slice(dset,dspace,plist,buffer,nvalues,slice_offset,total)
             do i=1,chunk_grids
                if(grid<1.or.grid>size(next))then
                   status=1
                   exit
                end if
                do ind=1,twotondim
                   base=((i-1)*twotondim+ind-1)*snrt_checkpoint_file_width
                   call snrt_state_restore_cell(ICELL_OF(grid,ind), &
                        buffer(base+1:base+snrt_checkpoint_file_width),err,validate_only=pass==1)
                   status=max(status,err)
                end do
                grid=next(grid)
             end do
             call require_ok(status)
          end do
          if(grid/=0)status=max(status,1)
          call require_ok(status)
          call snrt_hdf5_stream_close(dset,dspace,plist)
          deallocate(buffer)
       end if
    end do
    end do
    call hdf5_close_group(grp)
    if(myid==1)write(*,*)'SNRT_HDF5_RADIATION_RESTORE_PASS'
  end subroutine
end module
