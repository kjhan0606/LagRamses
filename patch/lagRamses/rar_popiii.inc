  ! Restricted primordial SSP only. Heger & Woosley 2010, VizieR J/ApJ/724/341
  ! S4 1.2 B no mixing, Schaerer 2002 Table 4 no-mass-loss lifetimes.
  ! Salpeter over 10-100 Msun. Terminal release, no separate wind or Ia.
  real(stellar_dp) function p3_turnoff(t_myr) result(m)
    real(stellar_dp),intent(in)::t_myr
    real(stellar_dp)::w
    integer::i
    m=p3_imf_hi
    if(t_myr<=p3_life_myr(size(p3_life_myr)))return
    do i=2,size(p3_life_myr)
       if(t_myr>=p3_life_myr(i))then
          w=log(t_myr/p3_life_myr(i))/log(p3_life_myr(i-1)/p3_life_myr(i))
          m=max(p3_imf_lo,min(p3_imf_hi,p3_life_mass(i)*(p3_life_mass(i-1)/p3_life_mass(i))**w))
          return
       endif
    enddo
  end function

  subroutine p3_integral(lo,hi,gas,events,dead)
    real(stellar_dp),intent(in)::lo,hi
    real(stellar_dp),intent(out)::gas(12),events,dead
    real(stellar_dp),parameter::norm=(p3_imf_lo**(-p3_mass_exponent)-p3_imf_hi**(-p3_mass_exponent))/p3_mass_exponent
    real(stellar_dp)::a,b,x,y,n,dm,w,h
    integer::i
    gas=0d0
    events=0d0
    dead=0d0
    do i=1,size(p3_mass)-1
       x=p3_mass(i)
       y=p3_mass(i+1)
       a=max(x,lo)
       b=min(y,hi)
       if(b<=a)cycle
       ! Integrate 1 and M against M^-2.35. Use a midpoint for narrow
       ! slices to avoid cancellation when the two limits nearly coincide.
       h=(b-a)/a
       if(h<p3_narrow_limit)then
          n=(b-a)*((a+b)*0.5d0)**(-p3_midpoint_exponent)/norm
          dm=n*(a+b)*0.5d0
       else
          n=(a**(-p3_number_exponent)-b**(-p3_number_exponent))/(p3_number_exponent*norm)
          dm=(a**(-p3_mass_exponent)-b**(-p3_mass_exponent))/(p3_mass_exponent*norm)
       endif
       w=(dm-x*n)/(y-x)
       gas=gas+(n-w)*p3_grid(i,:)+w*p3_grid(i+1,:)
       events=events+n
       dead=dead+dm
    enddo
  end subroutine

  subroutine p3_source(birth,t0,t1,src,budget,status_p3)
    use stellar_enrichment_contract,only:clear_source
    use stellar_population_ledger,only:clear_population_ledger
    real(stellar_dp),intent(in)::birth,t0,t1
    type(stellar_source_t),intent(out)::src
    type(stellar_population_ledger_t),intent(out)::budget
    integer,intent(out)::status_p3
    real(stellar_dp)::gas(12),cum(12),lo,hi,n,nd,dead,dm
    status_p3=5
    call clear_source(src)
    call clear_population_ledger(budget)
    if(.not.all(ieee_is_finite([birth,t0,t1])).or.birth<=0.or.t0<0.or.t1<=t0)return
    lo=p3_turnoff(t1*p3_gyr_to_myr)
    hi=p3_turnoff(t0*p3_gyr_to_myr)
    call p3_integral(lo,hi,gas,n,dm)
    call p3_integral(lo,p3_imf_hi,cum,nd,dead)
    if(any(gas<0).or.any(cum<0).or.sum(gas)>dm.or.sum(cum)>dead.or.dead>1d0+p3_ledger_tolerance)return
    src%returned_mass=birth*sum(gas)
    src%ejected_mass=birth*gas(1:p3_tracked_elements)
    src%energy=birth*n*p3_event_energy
    src%channel_energy(channel_snii)=src%energy
    src%channel_returned_mass(channel_snii)=src%returned_mass
    src%channel_ejected_mass(channel_snii,:)=src%ejected_mass
    budget%initial_mass=birth
    budget%returned_mass=birth*sum(cum)
    budget%living_mass=birth*max(0d0,1d0-dead)
    ! Implied retained mass, not a tabulated remnant mass.
    budget%remnant_mass=birth*(dead-sum(cum))
    budget%tracked_ejecta_mass=birth*sum(cum(1:p3_tracked_elements))
    budget%untracked_ejecta_mass=birth*cum(12)
    budget%channel_returned_mass(channel_snii)=budget%returned_mass
    budget%channel_remnant_mass(channel_snii)=budget%remnant_mass
    budget%channel_tracked_ejecta_mass(channel_snii)=budget%tracked_ejecta_mass
    budget%channel_untracked_ejecta_mass(channel_snii)=budget%untracked_ejecta_mass
    status_p3=0
  end subroutine
