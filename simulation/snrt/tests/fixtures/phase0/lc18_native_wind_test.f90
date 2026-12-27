program lc18_native_wind_test
  use stellar_enrichment_config
  use stellar_yield_tables
  use stellar_yield_audit
  use stellar_yield_provider
  use stellar_enrichment_driver
  use stellar_enrichment_contract
  use stellar_population_ledger
  use stellar_ssp_sources, only: integrate_ssp_channel
  implicit none
  type(stellar_yield_table_t)::table
  type(stellar_cumulative_t)::wind,terminal
  type(stellar_population_t)::pop
  type(stellar_source_t)::whole,early,late
  type(stellar_population_ledger_t)::ledger
  character(len=1024)::path,history,mode
  real(stellar_dp)::final_age
  logical::lowmass,strict_set_r,legacy_set_r,reject_history
  integer::ierr,i,row
  call get_command_argument(1,path);call get_command_argument(2,history)
  call get_command_argument(3,mode)
  lowmass=trim(mode)=='sukhbold_low'
  strict_set_r=trim(mode)=='strict_set_r'
  legacy_set_r=trim(mode)=='legacy_set_r'
  reject_history=trim(mode)=='reject_history'
  if(len_trim(mode)>0.and..not.(lowmass.or.strict_set_r.or.legacy_set_r.or.reject_history))stop 20
  final_age=.01d0
  call set_enrichment_defaults()
  high_mass_model='wind_only_collapse';enable_agb=.false.
  configured_channel_mass_min(1)=40;configured_channel_mass_min(3)=40
  if(lowmass)then
     configured_channel_mass_min(1)=9;configured_channel_mass_min(3)=9
     configured_channel_mass_max(1)=13;configured_channel_mass_max(3)=13
     final_age=.1d0
  endif
  if(strict_set_r.or.legacy_set_r.or.reject_history)then
     high_mass_model='source_consistent'
     configured_channel_mass_min([channel_wind,channel_snii])=13d0
     final_age=.03d0
  endif
  call load_yield_table(trim(path),table,ierr)
  if(ierr/=0)stop 1
  call prepare_high_mass_history(table,trim(history),ierr)
  if(reject_history)then
     if(ierr==0)stop 32
     print *, 'LC18_SET_R_INVALID_HISTORY_REJECTED'
     stop
  endif
  if(ierr/=0.or..not.table%net_yield_diagnostic_unavailable)stop 2
  if(uses_lc18_set_r_cutoff(table).neqv.strict_set_r)stop 21
  do i=1,size(table%hm_mass)
     row=table%hm_wind_row(i)
     call evaluate_channel_cumulative(table,1,table%hm_mass(i),table%hm_z(i),table%hm_age(i),wind,ierr)
     if(ierr/=0.or.wind%returned_mass/=table%returned_mass(row))stop 3
     if(any(wind%ejected_mass/=table%ejected_mass(row,:)))stop 4
     call evaluate_channel_cumulative(table,3,table%hm_mass(i),table%hm_z(i),table%hm_age(i),terminal,ierr)
     if(ierr/=0)stop 5
     if(lowmass.or.((strict_set_r.or.legacy_set_r).and.table%hm_mass(i)<=25d0))then
        if(terminal%returned_mass<=0.or.terminal%energy/=table%energy(table%hm_terminal_row(i)))stop 15
     else
        if(terminal%returned_mass/=0.or.terminal%energy/=0)stop 5
     endif
     if(abs(wind%returned_mass+terminal%returned_mass+terminal%remnant_mass-table%hm_mass(i))>1d-10)stop 6
     call evaluate_channel_cumulative(table,1,table%hm_mass(i),table%hm_z(i),.5d0*table%hm_age(i),wind,ierr)
     if(ierr/=0.or.abs(wind%returned_mass-.5d0*table%returned_mass(row))>1d-10)stop 7
     if(abs(wind%energy-.5d0*table%energy(row))>1d-12*table%energy(row))stop 8
  enddo
  call evaluate_channel_cumulative(table,1,60d0,0d0,.01d0,wind,ierr)
  if(ierr==0)stop 9
  pop%initial_mass=10000;pop%current_mass=10000;pop%birth_metallicity=.01d0
  if(lowmass)then
     pop%birth_metallicity=.02d0
     if(size(table%hm_mass)/=17)stop 16
     call evaluate_channel_cumulative(table,3,9d0,.019d0,.1d0,terminal,ierr)
     if(ierr==0)stop 17
     call evaluate_channel_cumulative(table,3,8.999d0,.02d0,.1d0,terminal,ierr)
     if(ierr==0)stop 18
     call evaluate_channel_cumulative(table,3,13.001d0,.02d0,.1d0,terminal,ierr)
     if(ierr==0)stop 19
  endif
  pop%imf_id=2;pop%imf_mass_min=.08d0;pop%imf_mass_max=120
  pop%yield_basis_id=yield_basis_per_star_cumulative
  call compute_stellar_source_increment(table,pop,0d0,final_age,configured_channel_mass_min, &
       configured_channel_mass_max,64,whole,ierr,ledger)
  if(ierr/=0.or.whole%returned_mass<=0)stop 10
  call compute_stellar_source_increment(table,pop,0d0,.002d0,configured_channel_mass_min, &
       configured_channel_mass_max,64,early,ierr)
  if(ierr/=0)stop 11
  call compute_stellar_source_increment(table,pop,.002d0,final_age,configured_channel_mass_min, &
       configured_channel_mass_max,64,late,ierr)
  if(ierr/=0.or.abs(whole%returned_mass-early%returned_mass-late%returned_mass)>1d-9)stop 12
  if(abs(whole%energy-early%energy-late%energy)>1d-12*whole%energy)stop 13
  if(abs(ledger%living_mass+ledger%remnant_mass+ledger%returned_mass-10000d0)>1d-9)stop 14
  if(strict_set_r.or.legacy_set_r)call check_set_r()
  print *, 'LC18_NATIVE_WIND_TEST_OK',size(table%hm_mass),whole%returned_mass,whole%energy
  if(lowmass)print *, 'SUKHBOLD_LOW_MASS_NATIVE_TEST_OK',whole%channel_returned_mass(3),whole%channel_energy(3)
contains
  subroutine check_set_r()
    real(stellar_dp)::z,mass
    real(stellar_dp),parameter::masses(4)=[25d0,nearest(25d0,1d0),26d0,30d0]
    integer::j,k
    logical::explodes
    do j=1,size(table%hm_mass)
       if(table%hm_mass(j)/=25d0)cycle
       z=table%hm_z(j)
       do k=1,size(masses)
          mass=masses(k)
          call evaluate_channel_cumulative(table,channel_wind,mass,z,final_age,wind,ierr)
          if(ierr/=0)stop 22
          call evaluate_channel_cumulative(table,channel_snii,mass,z,final_age,terminal,ierr)
          if(ierr/=0)stop 23
          explodes=k==1.or.(legacy_set_r.and.k<=3)
          if(explodes)then
             if(terminal%returned_mass<=0.or.terminal%energy<=0)stop 24
          else
             if(terminal%returned_mass/=0.or.terminal%energy/=0.or.any(terminal%ejected_mass/=0))stop 25
          endif
          if(abs(wind%returned_mass+terminal%returned_mass+terminal%remnant_mass-mass)>1d-11)stop 26
       enddo
       pop%birth_metallicity=z
       call integrate_ssp_channel(table,pop,channel_snii,final_age,25d0,27.5d0,1,terminal,ierr)
       if(ierr/=0)stop 27
       if(strict_set_r)then
          if(terminal%returned_mass/=0.or.terminal%energy/=0.or.any(terminal%ejected_mass/=0))stop 28
       else
          if(terminal%returned_mass<=0.or.terminal%energy<=0)stop 29
       endif
       call integrate_ssp_channel(table,pop,channel_wind,final_age,13d0,120d0,64,wind,ierr)
       if(ierr/=0)stop 30
       call integrate_ssp_channel(table,pop,channel_snii,final_age,13d0,120d0,64,terminal,ierr)
       if(ierr/=0)stop 31
       write(*,'(A,1X,A,7(1X,ES22.14))') 'LC18_10000_MSUN_SSP',trim(mode),z, &
            wind%ejected_mass([elem_o,elem_mg,elem_fe]),terminal%ejected_mass([elem_o,elem_mg,elem_fe])
    enddo
  end subroutine check_set_r
end program lc18_native_wind_test
