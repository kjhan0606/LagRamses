program test_rar_popiii
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use stellar_enrichment_config, only: stellar_dp,channel_snii
  use stellar_enrichment_contract, only: stellar_source_t
  use stellar_population_ledger, only: stellar_population_ledger_t
  implicit none
#include "rar_popiii_constants.inc"
#include "rar_popiii_data.inc"
  type(stellar_source_t)::src
  type(stellar_population_ledger_t)::budget
  integer::k,status
  real(8)::birth,edges(10),cumulative(13),expected(13),delta(13),err
  edges=[0d0,2d0,3d0,5d0,9.444816217769832d0,10d0,15d0,20d0,40d0,1000d0]*1d-3
  birth=1234567d0
  call p3_source(birth,0d0,1d0,src,budget,status)
  if(status/=0)error stop 1
  expected=[src%returned_mass,src%energy,src%ejected_mass]
  if(any(expected<=0))error stop 2
  cumulative=0d0
  do k=2,size(edges)
     call p3_source(birth,edges(k-1),edges(k),src,budget,status)
     if(status/=0)error stop 3
     delta=[src%returned_mass,src%energy,src%ejected_mass]
     if(any(delta<0).or..not.all(ieee_is_finite(delta)))error stop 4
     if((k==2.or.k==size(edges)).and.any(delta/=0d0))error stop 5
     cumulative=cumulative+delta
     if(abs(cumulative(1)+budget%living_mass+budget%remnant_mass-birth)>1d-12*birth)error stop 6
     if(abs(sum(cumulative(3:))+budget%untracked_ejecta_mass-cumulative(1))>1d-12*birth)error stop 7
  enddo
  err=maxval(abs(cumulative/expected-1d0))
  if(err>1d-11)error stop 8
  print *, 'RAR_POPIII_SPLIT_MAX_REL',err,'PASS'
contains
#include "rar_popiii.inc"
end program
