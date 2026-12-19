program test_rar_composite_birth
  use amr_parameters
  use poisson_commons, only: qh_zoom_tracer
  use agn_feedback_deposition, only: agn_accrete_scalars,agn_withdraw_cell,agn_deposit_material
  implicit none
  logical :: ok,stars(5),seeds(5)
  integer :: selected(19),ns,ms,rc,j
  real(dp) :: gas(5,19),row(19),before(19),loaded,bulk(3),frac(14),debt
  hydro=.true.; pic=.true.; cosmo=.true.; poisson=.true.; metal=.true.
  gpu_hydro=.false.; gpu_particle=.false.; gpu_poisson=.false.; gpu_fft=.false.
  sink=.true.; bondi=.true.; levelmin=8; nlevelmax=14; filetype='grafic'
  initfile=' ';initfile(:7)='ic';m_refine=8._dp
  omega_b=.0493017_dp;omega_m=omega_b;ivar_refine=0;ic_refmap_fixed=.false.
  rar_composite_birth=.true.;rar_birth_level=14;rar_birth_cut=.5_dp
  use_mond=.true.
  call check_birth(ok,7)
  if(.not.ok)error stop 301
  rar_early_gas_refine=.true.;cooling=.true.;rar_birth_level=16;nlevelmax=17
  call check_birth(ok,7)
  if(.not.ok)error stop 413
  r_refine(1)=1._dp
  call check_birth(ok,7)
  if(ok)error stop 414
  r_refine(1)=-1._dp
  if(.not.rar_early_gas_cell(15,8._dp,5._dp,8._dp))error stop 415
  if(rar_early_gas_cell(16,8._dp,5._dp,8._dp))error stop 416
  rar_early_gas_refine=.false.;cooling=.false.;rar_birth_level=14;nlevelmax=14
  use_mond=.false. ! Same selection for the baryon-only Newtonian control.
  call check_birth(ok,7)
  if(.not.ok)error stop 302
  omega_m=.315_dp
  call check_birth(ok,7)
  if(ok)error stop 303
  omega_m=omega_b;rar_birth_level=13
  call check_birth(ok,7)
  if(ok)error stop 304
  rar_birth_level=14;rar_adaptive_birth=.true.
  call check_birth(ok,7)
  if(ok)error stop 305
  rar_adaptive_birth=.false.
  gas=0._dp;gas(:,1)=[1._dp,2._dp,3._dp,4._dp,5._dp]
  gas(:,18)=14._dp/128;gas(:,19)=[.49_dp,.5_dp,.51_dp,.75_dp,1._dp]
  stars=[.true.,.true.,.true.,.true.,.false.];seeds=stars
  call star_geometry(14,gas,stars)
  gas(:,19)=gas(:,19)*gas(:,1)
  call sink_geometry(14,gas,seeds)
  if(any(stars.neqv.[.false.,.false.,.true.,.true.,.false.]).or.any(stars.neqv.seeds))error stop 306
  seeds=.true.;call sink_geometry(13,gas,seeds)
  if(any(seeds))error stop 307
  call agn_select_scalar_fields(selected,ns,ms,rc)
  if(rc==0)error stop 308
  qh_zoom_tracer=.true.
  call agn_select_scalar_fields(selected,ns,ms,rc)
  if(rc/=0.or.ns/=14.or.ms/=1.or.any(selected(:14)/=[(j,j=6,19)]))error stop 309
  row=0._dp;row(1)=8._dp;row(5)=16._dp;row(7)=6._dp;row(8)=2._dp
  row(18:19)=8._dp*[14._dp/128,.75_dp]
  call agn_accrete_scalars(row,selected(:14),1,1._dp,1._dp,rc,5)
  row(1)=row(1)-1._dp
  if(rc/=0.or.any(abs(row(18:19)/row(1)-[14._dp/128,.75_dp])>1e-14_dp))error stop 310
  before=row
  call agn_withdraw_cell(row,selected(:14),1,1._dp,1._dp,loaded,bulk,frac,rc)
  if(rc/=0.or.any(abs(frac(13:14)-[14._dp/128,.75_dp])>1e-14_dp))error stop 311
  call agn_deposit_material(row,selected(:14),1,frac,loaded,bulk*loaded,0._dp, &
       1._dp,5._dp/3,1._dp,1.e9_dp,debt,rc)
  if(rc/=0.or.maxval(abs(row-before))>1.e-14_dp)error stop 312
  print *, 'Composite birth and two-tracer transport checks passed'
end program
