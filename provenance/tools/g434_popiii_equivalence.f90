program g434_popiii_equivalence
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use stellar_enrichment_config, only: stellar_dp,channel_snii
  use stellar_enrichment_contract, only: stellar_source_t
  use stellar_population_ledger, only: stellar_population_ledger_t
  implicit none
#include "rar_popiii_constants.inc"
#include "rar_popiii_data.inc"
  type(stellar_source_t)::src
  type(stellar_population_ledger_t)::budget
  integer::i,j,status
  real(stellar_dp)::edges(10),values(17)
  integer(int64)::bits(17)
  edges=[0d0,2d0,3d0,5d0,9.444816217769832d0,10d0,15d0,20d0,40d0,1000d0]*1d-3
  do i=1,size(edges)-1
     do j=i+1,size(edges)
        call p3_source(1234567d0,edges(i),edges(j),src,budget,status)
        if(status/=0)error stop 1
        values=[src%returned_mass,src%energy,src%ejected_mass,budget%living_mass, &
             budget%remnant_mass,budget%tracked_ejecta_mass,budget%untracked_ejecta_mass]
        if(.not.all(ieee_is_finite(values)))error stop 2
        bits=transfer(values,bits)
        write(*,'(2(i0,1x),17(z16.16,1x))')i,j,bits
     enddo
  enddo
contains
#include "rar_popiii.inc"
end program
