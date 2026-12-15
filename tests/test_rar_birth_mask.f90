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
  call check_jet(0.75_dp,0.375_dp,[0.5625_dp,5._dp/12._dp])
  call check_jet(0.25_dp,0.625_dp,[0.4375_dp,7._dp/12._dp])
  call check_jet(0.75_dp,0.375_dp,[0.5625_dp,0.5625_dp],.true.)
  print *, 'RAR birth mask and donor fraction checks passed'
contains
  subroutine check_jet(donor_tag, ambient_tag, expected, equal_mass)
    use agn_feedback_deposition, only: agn_pack_load,agn_unpack_load,agn_jet_geometry,agn_jet_delta
    implicit none
    logical, optional, intent(in) :: equal_mass
    real(dp), intent(in) :: donor_tag,ambient_tag,expected(2)
    real(dp), parameter :: volumes(3)=[1._dp,1._dp,8._dp], spin(3)=[0._dp,0._dp,1._dp]
    real(dp), parameter :: speed=2._dp
    real(dp) :: gas(18,3),total(18),payload(17),bulk(3),material(13),mass,weights(2,2),axis(3)
    real(dp) :: dm,dpjet(3),de,debt,tag(2),norm(2)
    integer :: j,rc
    logical :: star_ok,sink_ok
    ! Conservative densities. Hydrogen, helium and oxygen close the mass budget.
    gas=0._dp
    gas(1,:)=[8._dp,1._dp,1._dp]
    gas(2,1)=4._dp
    gas(5,:)=[9._dp,1._dp,1._dp]
    gas(6,:)=[1._dp,0._dp,0._dp]
    gas(7,:)=[5._dp,0.75_dp,0.75_dp]
    gas(8,:)=0.25_dp*gas(1,:)
    gas(11,:)=gas(6,:)
    gas(18,:)=[8._dp*donor_tag,ambient_tag,ambient_tag]
    if(present(equal_mass))then
       if(equal_mass)gas(:,3)=gas(:,3)/volumes(3)
    endif
    total=matmul(gas,volumes)
    call agn_withdraw_cell(gas(:,1),fields,1,3._dp,volumes(1),mass,bulk,material,rc)
    if(rc/=0.or.mass/=2._dp)error stop 30
    call agn_pack_load(mass,bulk,material,payload)
    mass=0._dp
    bulk=0._dp
    material=0._dp
    call agn_unpack_load(payload,mass,bulk,material)
    if(material(13)/=donor_tag.or.mass/=2._dp)error stop 31
    call agn_jet_geometry(spin,spin,2._dp,weights(:,1),axis)
    call agn_jet_geometry(-spin,spin,2._dp,weights(:,2),axis)
    norm=matmul(weights,volumes(2:3))
    do j=1,2
       call agn_jet_delta(mass,weights(:,j),norm,bulk,axis,speed,dm,dpjet,de)
       if(dm*volumes(j+1)/=1._dp)error stop 32
       call agn_deposit_material(gas(:,j+1),fields,1,material,dm,dpjet,de, &
            volumes(j+1),5._dp/3,1._dp,1.e9_dp,debt,rc)
       if(rc/=0.or.debt/=0._dp)error stop 33
       if(abs(gas(11,j+1)*volumes(j+1)-0.125_dp)>1.e-14_dp)error stop 40
       if(gas(6,j+1)/=gas(11,j+1))error stop 41
       tag(j)=gas(18,j+1)/gas(1,j+1)
       star_ok=rar_birth_allowed(14-j,tag(j),1._dp)
       sink_ok=rar_birth_allowed(14-j,gas(18,j+1),gas(1,j+1))
       if(star_ok.neqv.sink_ok)error stop 34
       if(star_ok.neqv.(expected(j)>rar_birth_cut))error stop 35
       if(rar_birth_allowed(11,tag(j),1._dp))error stop 36
    enddo
    if(maxval(abs(tag-expected))>1.e-14_dp)error stop 37
    total(5)=total(5)+0.5_dp*mass*speed**2
    if(maxval(abs(matmul(gas,volumes)-total))>1.e-13_dp)error stop 38
    if(maxval(abs(sum(gas(7:17,:),dim=1)-gas(1,:)))>1.e-14_dp)error stop 39
    print '(a,3f10.6)', 'Jet tracer before and after on small and large cells ',ambient_tag,tag
  end subroutine
end program
