program test_rar_birth_mask
  use amr_parameters, only: dp,rar_birth_level,rar_birth_cut,rar_birth_allowed,rar_seed_densities
  use amr_parameters, only: hydro,pic,cosmo,ic_refmap_fixed,ivar_refine,metal,gpu_hydro,levelmin,nlevelmax,sink,bondi
  use agn_feedback_deposition, only: agn_accrete_scalars,agn_withdraw_cell,agn_deposit_material
  use poisson_commons, only: qh_zoom_tracer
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
  block
    use amr_parameters, only: rar_adaptive_birth,initfile,poisson,filetype,gpu_particle, &
         var_cut_refine,m_refine,mass_cut_refine,omega_b,omega_m,void_web_refine,nrestart,informat
    use amr_parameters, only: rar_early_gas_refine,rar_early_gas_cell,cooling,q_refine_holdback,nlevel_collapse
    use amr_parameters, only: rar_adaptive_restart_level
    real(dp)::gas(5,18),mass
    logical::stars(5),seeds(5)
    if(rar_adaptive_birth)error stop 101
    rar_adaptive_birth=.true.
    call check_birth(ok,7)
    if(ok)error stop 102
    ic_refmap_fixed=.false.; ivar_refine=18; var_cut_refine=0.5_dp
    filetype='grafic'; initfile(:5)='ic'; poisson=.true.; gpu_particle=.false.
    nlevelmax=13; m_refine=8._dp
    omega_b=.04930169880390167_dp; omega_m=.3149999976158142_dp
    mass=(1._dp-omega_b/omega_m)*0.5_dp**36
    mass_cut_refine=2*mass
    call check_birth(ok,7)
    if(.not.ok)error stop 103
    ! read_params shifts the raw GRAFIC paths to their actual mesh levels.
    initfile=' ';initfile(8:12)='ic'
    block
      real(dp)::gas_mass
      gas_mass=(omega_b/omega_m)*0.5_dp**36
      if(rar_adaptive_restart_level(gas_mass,13)/=12)error stop 420
      if(rar_adaptive_restart_level(8*gas_mass,13)/=-1)error stop 421
      if(rar_adaptive_restart_level(gas_mass,11)/=-1)error stop 422
      initfile(10)=' ';initfile(13)='ic'
      if(rar_adaptive_restart_level(gas_mass,13)/=-1)error stop 423
    end block
    initfile=' ';initfile(:5)='ic'
    if(rar_early_gas_refine.or.rar_early_gas_cell(11,8._dp,6._dp,8._dp))error stop 401
    rar_early_gas_refine=.true.; cooling=.true.
    call check_birth(ok,7)
    if(ok)error stop 402
    rar_birth_level=14;nlevelmax=14
    call check_birth(ok,7)
    if(.not.ok)error stop 403
    if(.not.rar_early_gas_cell(13,8._dp,4.1_dp,8._dp))error stop 404
    if(rar_early_gas_cell(13,8._dp,4._dp,8._dp))error stop 405
    if(rar_early_gas_cell(14,8._dp,6._dp,8._dp))error stop 406
    if(rar_early_gas_cell(13,7.9_dp,6._dp,8._dp))error stop 407
    if(rar_early_gas_cell(13,8._dp,6._dp,0._dp))error stop 408
    if(rar_early_gas_cell(13,8._dp,6._dp,ieee_value(0._dp,ieee_quiet_nan)))error stop 409
    nlevel_collapse=1
    call check_birth(ok,7)
    if(ok)error stop 410
    nlevel_collapse=0;q_refine_holdback=.false.
    call check_birth(ok,7)
    if(ok)error stop 411
    q_refine_holdback=.true.;cooling=.false.
    call check_birth(ok,7)
    if(ok)error stop 412
    rar_early_gas_refine=.false.;rar_birth_level=12;nlevelmax=13
    rar_adaptive_birth=.false.
    call check_birth(ok,7)
    if(ok)error stop 104
    rar_adaptive_birth=.true.
    mass_cut_refine=mass
    call check_birth(ok,7)
    if(ok)error stop 105
    mass_cut_refine=8*mass
    call check_birth(ok,7)
    if(.not.ok)error stop 106
    mass_cut_refine=9*mass
    call check_birth(ok,7)
    if(ok)error stop 107
    mass_cut_refine=2*mass
    m_refine(5)=0._dp
    call check_birth(ok,7)
    if(ok)error stop 108
    m_refine(5)=8._dp
    initfile(2)=' '
    call check_birth(ok,7)
    if(ok)error stop 109
    initfile(2)='ic'
    ivar_refine=17
    call check_birth(ok,7)
    if(ok)error stop 110
    ivar_refine=18
    void_web_refine=.true.
    call check_birth(ok,7)
    if(ok)error stop 111
    void_web_refine=.false.
    nrestart=1
    call check_birth(ok,7)
    if(ok)error stop 112
    informat='hdf5'
    call check_birth(ok,7)
    if(.not.ok)error stop 122
    informat='original'; nrestart=0
    var_cut_refine=.4_dp
    call check_birth(ok,7)
    if(ok)error stop 118
    var_cut_refine=.5_dp
    mass_cut_refine=ieee_value(1._dp,ieee_quiet_nan)
    call check_birth(ok,7)
    if(ok)error stop 119
    mass_cut_refine=2*mass
    rar_birth_level=11
    call check_birth(ok,7)
    if(ok)error stop 120
    rar_birth_level=12
    rar_birth_cut=.4_dp
    call check_birth(ok,7)
    if(ok)error stop 113
    rar_birth_cut=.7_dp
    call check_birth(ok,7)
    if(.not.ok)error stop 114
    gas=0._dp
    gas(:,1)=[1._dp,2._dp,4._dp,8._dp,16._dp]
    gas(:,18)=[.45_dp,.6_dp,.7_dp,.75_dp,1._dp]
    stars=[.true.,.true.,.true.,.true.,.false.]
    seeds=stars
    call star_geometry(12,gas,stars)
    gas(:,18)=gas(:,18)*gas(:,1)
    call sink_geometry(12,gas,seeds)
    if(any(stars.neqv.seeds).or.any(stars.neqv.[.false.,.false.,.false.,.true.,.false.]))error stop 115
    seeds=.true.
    call sink_geometry(11,gas,seeds)
    if(any(seeds))error stop 121
    gas(:,18)=gas(:,18)/gas(:,1)
    stars=.true.
    call star_geometry(11,gas,stars)
    if(any(stars))error stop 116
    rar_adaptive_birth=.false.;rar_birth_level=0;rar_birth_cut=-1._dp
    stars=.true.
    call star_geometry(11,gas,stars)
    if(any(stars.neqv.[.false.,.true.,.true.,.true.,.true.]))error stop 117
    ic_refmap_fixed=.true.; ivar_refine=0; nlevelmax=12
    rar_birth_level=12; rar_birth_cut=.5_dp
  end block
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
  ! QUMOND uses the gas level / 128, independently of the LCDM birth mask.
  rar_birth_level=0
  qh_zoom_tracer=.true.
  call agn_select_scalar_fields(selected,nfields,metal_slot,ierr)
  if(ierr/=0.or.nfields/=13.or.metal_slot/=1.or.any(selected(:13)/=[(i,i=6,18)]))error stop 201
  fields=selected(:13)
  row=initial
  row(18)=row(1)*14._dp/128
  call agn_accrete_scalars(row,fields,1,1._dp,1._dp,ierr,5)
  if(ierr/=0.or.abs(row(18)/(row(1)-1._dp)-14._dp/128)>1.e-14_dp)error stop 202
  call check_jet(14._dp/128,10._dp/128,[12._dp/128,94._dp/(9*128)])
  qh_zoom_tracer=.false.
  call agn_select_scalar_fields(selected,nfields,metal_slot,ierr)
  if(ierr/=0.or.nfields/=12)error stop 203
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
       if(qh_zoom_tracer)cycle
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
