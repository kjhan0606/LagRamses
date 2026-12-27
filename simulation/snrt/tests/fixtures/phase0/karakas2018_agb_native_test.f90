program karakas2018_agb_native_test
  use stellar_enrichment_config
  use stellar_enrichment_contract
  use stellar_enrichment_driver
  use stellar_population_ledger
  use stellar_yield_audit
  use stellar_yield_provider
  use stellar_yield_tables
  implicit none
  real(stellar_dp), parameter :: smc_z=.0028d0, mass=2d0, final_age=20d0, tolerance=1d-11
  real(stellar_dp), parameter :: neighbors(2)=[.001d0,.007d0]
  type(stellar_yield_table_t) :: table, co_inventory
  type(stellar_cumulative_t) :: smc, early, outer, blended, one
  type(stellar_population_t) :: population
  type(stellar_source_t) :: ejecta
  type(stellar_population_ledger_t) :: ledger
  character(len=1024) :: yields_path, history_path
  integer :: i, row, smc_row, ierr

  call get_command_argument(1,yields_path)
  call get_command_argument(2,history_path)
  call set_enrichment_defaults()
  high_mass_model='source_consistent'
  enable_agb=.true.
  enable_snia=.false.
  enable_pisn=.false.
  configured_channel_mass_min([channel_wind,channel_snii])=13d0
  configured_channel_mass_min(channel_agb)=2d0
  configured_channel_mass_max(channel_agb)=7d0
  call load_yield_table(trim(yields_path),table,ierr)
  if(ierr/=0) error stop 'primary yield load'
  call prepare_high_mass_history(table,trim(history_path),ierr)
  if(ierr/=0) error stop 'primary history audit'
  if(count(table%birth_metallicity(table%agb_terminal_row)==smc_z)/=20) error stop 'K18 mass grid'

  smc_row=0
  do i=1,size(table%agb_terminal_row)
     row=table%agb_terminal_row(i)
     if(table%birth_metallicity(row)/=smc_z)cycle
     call evaluate_channel_cumulative(table,channel_agb,table%initial_mass(row),smc_z,table%age_gyr(row),one,ierr)
     if(ierr/=0.or.abs(one%returned_mass+one%remnant_mass-table%initial_mass(row))>tolerance) &
          error stop 'K18 native mass closure'
     if(sum(one%ejected_mass)>one%returned_mass)error stop 'K18 native elemental budget'
     if(table%initial_mass(row)==mass)smc_row=row
  enddo
  if(smc_row==0) error stop 'K18 two-solar-mass reference missing'
  call evaluate_channel_cumulative(table,channel_agb,mass,smc_z,nearest(table%age_gyr(smc_row),-1d0),early,ierr)
  if(ierr/=0.or.early%returned_mass/=0.or.early%remnant_mass/=0) error stop 'premature K18 return'
  call evaluate_channel_cumulative(table,channel_agb,mass,smc_z,table%age_gyr(smc_row),smc,ierr)
  if(ierr/=0.or.abs(smc%returned_mass-1.341d0)>tolerance.or.abs(smc%remnant_mass-.659d0)>tolerance) &
       error stop 'K18 source endpoint'
  if(any(smc%net_yield/=0)) error stop 'unavailable signed net yields contributed to runtime'

  do i=1,size(neighbors)
     call evaluate_channel_cumulative(table,channel_agb,mass,neighbors(i),final_age,outer,ierr)
     if(ierr/=0) error stop 'neighboring AGB source missing'
     call evaluate_channel_cumulative(table,channel_agb,mass,.5d0*(smc_z+neighbors(i)),final_age,blended,ierr)
     if(ierr/=0) error stop 'K18 AGB metallicity mixture'
     if(maxval(abs(blended%ejected_mass-.5d0*(smc%ejected_mass+outer%ejected_mass)))>tolerance) &
          error stop 'wrong mixture around the exact K18 knot'
     if(abs(blended%returned_mass+blended%remnant_mass-mass)>tolerance) error stop 'mixture mass closure'
  enddo

  co_inventory=table
  co_inventory%co_wd_inventory_only=.true.
  call evaluate_channel_cumulative(table,channel_agb,7d0,smc_z,final_age,one,ierr)
  if(ierr/=0.or.one%remnant_mass<=0) error stop 'K18 ONe remnant missing'
  call evaluate_channel_cumulative(co_inventory,channel_agb,7d0,smc_z,final_age,outer,ierr)
  if(ierr/=0.or.outer%remnant_mass/=0.or.outer%returned_mass/=one%returned_mass) &
       error stop 'K18 ONe remnant entered the CO WD inventory'

  population%initial_mass=1d4
  population%current_mass=1d4
  population%birth_metallicity=smc_z
  population%imf_id=default_imf_id
  population%imf_mass_min=configured_imf_mass_min
  population%imf_mass_max=configured_imf_mass_max
  population%yield_basis_id=yield_basis_per_star_cumulative
  call compute_stellar_source_increment(table,population,0d0,final_age,configured_channel_mass_min, &
       configured_channel_mass_max,64,ejecta,ierr,ledger)
  if(ierr/=0.or.ejecta%channel_returned_mass(channel_agb)<=0)error stop 'primary AGB SSP integration'
  if(abs(ledger%returned_mass+ledger%remnant_mass+ledger%living_mass-population%initial_mass)>1d-8) &
       error stop 'primary AGB SSP mass ledger'
  print '(A,ES22.14)', 'K18_2MSUN_ENDPOINT_AGE_YR ',table%age_gyr(smc_row)*1d9
  print '(A,F15.8)', 'K18_10000MSUN_SSP_AGB_RETURN ',ejecta%channel_returned_mass(channel_agb)
  print '(A)', 'K18_NATIVE_AGB_MASS_MIXTURE_ONE_SSP_PASS'
end program karakas2018_agb_native_test
