! Characterize the existing untagged stellar return, without changing delivery.
program test_rar_ejecta_mask
  use amr_parameters, only: dp,rar_birth_level,rar_birth_cut,rar_birth_allowed
  use stellar_enrichment_config, only: channel_snii,elem_h,elem_he,elem_fe
  use stellar_enrichment_contract, only: stellar_source_t,clear_source
  use stellar_ramses_field_map, only: stellar_field_map_t
  use stellar_ramses_bridge, only: build_stellar_source_unew_delta,build_snia_budget_unew_delta
  use stellar_snia_physical_contract, only: snia_event_budget_t
  use stellar_native_units, only: solar_mass_cgs
  use stellar_snia_cell_deposition, only: snia_thermal_coupling_t,snia_thermal_all_to_total_energy
  use, intrinsic :: ieee_arithmetic
  implicit none
  type(stellar_field_map_t) :: fields
  type(stellar_source_t) :: src
  type(snia_event_budget_t) :: ia
  type(snia_thermal_coupling_t) :: coupling
  real(dp) :: row(18),generic(18),snia(18),v(3)
  integer :: i,ierr
  rar_birth_level=12
  rar_birth_cut=.5_dp
  fields%density_index=1
  fields%momentum_index=[2,3,4]
  fields%energy_index=5
  fields%total_metal_index=6
  fields%element_index=[(i,i=7,17)]
  v=0
  call clear_source(src)
  src%returned_mass=1
  src%channel_returned_mass(channel_snii)=1
  src%ejected_mass(elem_h)=.5_dp
  src%ejected_mass(elem_he)=.25_dp
  src%ejected_mass(elem_fe)=.25_dp
  src%channel_ejected_mass(channel_snii,:)=src%ejected_mass
  src%energy=1.e51_dp
  src%channel_energy(channel_snii)=src%energy
  call build_stellar_source_unew_delta(src,v,1._dp,solar_mass_cgs,solar_mass_cgs,1._dp,18,3,fields, &
       generic,1.e-10_dp,ierr,channel_resolved=.true.)
  if(ierr/=0.or..not.all(ieee_is_finite(generic)))error stop 1
  if(generic(18)/=0.or.generic(1)/=1.or.generic(6)/=.25_dp)error stop 2
  ia%wd_reservoir_debit=1.4_dp
  ia%returned_mass=1.3_dp
  ia%terminal_remnant_mass=.1_dp
  ia%energy=1.e51_dp
  ia%ejected_mass(elem_fe)=1.3_dp
  coupling%approved=.true.
  coupling%mode=snia_thermal_all_to_total_energy
  coupling%thermal_fraction=1
  coupling%include_event_momentum_kinetic=.true.
  call build_snia_budget_unew_delta(ia,coupling,v,1._dp,solar_mass_cgs,1._dp,18,1._dp, &
       1,5,[2,3,4],snia,1.e-10_dp,ierr,6,fields%element_index)
  if(ierr/=0.or..not.all(ieee_is_finite(snia)))error stop 3
  if(snia(18)/=0.or.abs(snia(1)-1.3_dp)>1.e-12_dp.or.abs(snia(6)-1.3_dp)>1.e-12_dp)error stop 4
  row=0
  row(1)=10
  row(7:8)=[7.5_dp,2.5_dp]
  row(18)=6
  if(.not.rar_birth_allowed(12,row(18),row(1)))error stop 5
  row=row+generic
  if(.not.rar_birth_allowed(12,row(18)/row(1),1._dp))error stop 6
  row=row+snia
  if(abs(sum(row(7:17))-row(1))>1.e-12_dp.or.abs(row(6)-1.55_dp)>1.e-12_dp)error stop 7
  if(rar_birth_allowed(12,row(18),row(1)).or.rar_birth_allowed(12,row(18)/row(1),1._dp))error stop 8
  if(abs(row(18)/row(1)-6._dp/12.3_dp)>1.e-12_dp)error stop 9
  print *, 'RAR_UNTAGGED_EJECTA fraction after both returns =',row(18)/row(1)
end program
