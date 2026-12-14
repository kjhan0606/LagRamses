program test_rar_birth_mask
  use amr_parameters, only: dp,rar_birth_level,rar_birth_cut,rar_birth_allowed,rar_seed_densities
  use amr_parameters, only: hydro,pic,cosmo,ic_refmap_fixed,ivar_refine,metal,gpu_hydro,levelmin,nlevelmax,sink,bondi
  use agn_feedback_deposition, only: agn_accrete_scalars,agn_withdraw_cell,agn_deposit_material
  use, intrinsic :: ieee_arithmetic
  implicit none
  logical::ok
  real(dp)::row(18),initial(18),fraction(13),velocity(3),loaded,deferred
  integer::fields(13),i,ierr,selected(18),nfields,metal_slot
  if(rar_birth_level/=0.or.rar_birth_cut/=-1._dp)error stop 1
  call agn_select_scalar_fields(selected,nfields,metal_slot,ierr)
  if(ierr/=0.or.nfields/=12.or.metal_slot/=1.or.any(selected(:12)/=[(i,i=6,17)]))error stop 16
  call check_birth(ok,6)
  if(.not.ok)error stop 18
  hydro=.true.; pic=.true.; cosmo=.true.; ic_refmap_fixed=.true.; ivar_refine=0
  metal=.true.; gpu_hydro=.false.; levelmin=8; nlevelmax=12; sink=.true.; bondi=.true.
  rar_birth_level=12
  call check_birth(ok,7)
  if(ok)error stop 19
  rar_birth_cut=0.5_dp
  call check_birth(ok,7)
  if(.not.ok)error stop 20
  call check_birth(ok,8)
  if(ok)error stop 21
  bondi=.false.
  call check_birth(ok,7)
  if(ok)error stop 22
  bondi=.true.
  if(rar_birth_allowed(11,1._dp,1._dp))error stop 2
  if(rar_birth_allowed(12,0.5_dp,1._dp))error stop 3
  if(rar_birth_allowed(12,4._dp,8._dp))error stop 4
  if(.not.rar_birth_allowed(12,0.75_dp,1._dp))error stop 5
  if(.not.rar_birth_allowed(12,6._dp,8._dp))error stop 6
  if(rar_birth_allowed(12,ieee_value(1._dp,ieee_quiet_nan),1._dp))error stop 7
  if(rar_birth_allowed(12,1._dp,0._dp))error stop 8
  row=0._dp
  row(1)=8._dp
  row(5)=16._dp
  row(6)=0.125_dp ! primitive metal
  row(7:17)=[5._dp,2._dp,(1._dp/9,i=1,9)]
  row(18)=6._dp
  initial=row
  row(1)=6._dp
  call rar_seed_densities(row(7:18),initial(1),row(1))
  if(row(6)/=initial(6))error stop 9
  if(any(abs(row(7:18)/row(1)-initial(7:18)/initial(1))>1.e-14_dp))error stop 10
  row(6)=row(6)*row(1)
  call agn_select_scalar_fields(selected,nfields,metal_slot,ierr)
  if(nfields/=13.or.metal_slot/=1)error stop 17
  fields=selected(:13)
  if(ierr/=0.or.any(fields/=[(i,i=6,18)]))error stop 11
  initial=row
  call agn_accrete_scalars(row,fields,1,1._dp,1._dp,ierr,5)
  if(ierr/=0)error stop 12
  row(1)=row(1)-1._dp
  if(any(abs(row(fields)/row(1)-initial(fields)/initial(1))>1.e-14_dp))error stop 13
  initial=row
  call agn_withdraw_cell(row,fields,1,1._dp,1._dp,loaded,velocity,fraction,ierr)
  if(ierr/=0.or.loaded/=1._dp.or.fraction(13)/=0.75_dp)error stop 14
  call agn_deposit_material(row,fields,1,fraction,loaded,velocity*loaded,0._dp, &
       1._dp,5._dp/3,1._dp,1.e9_dp,deferred,ierr)
  if(ierr/=0.or.maxval(abs(row-initial))>1.e-14_dp)error stop 15
  print *, 'RAR birth mask and donor fraction checks passed'
end program
