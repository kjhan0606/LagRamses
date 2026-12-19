! [MACRO] Consistency of sidm_type='yukawa_born' with sidm_angular='yukawa'.
! The sampled transfer fraction <1-cos> times the coded total must equal the
! analytic Born transfer cross section 2 sigma0/R^4 [ln(1+R^2)-R^2/(1+R^2)],
! R=v/v0.  Also pins the unchanged constant, yukawa and power_law laws.
program test_sidm_yukawa_born
  implicit none
  integer,parameter::dp=kind(1.0d0)
  integer,parameter::nq=2000000
  real(dp),parameter::sigma0=3.0d0,v0=100.0d0
  real(dp)::rr(6)=(/0.03d0,0.3d0,1.0d0,3.0d0,30.0d0,300.0d0/)
  real(dp)::v,stot,eps2,u,c,mean,st_code,st_ref,r2,x
  integer::k,i,nfail
  nfail=0
  do k=1,size(rr)
     v=rr(k)*v0; r2=rr(k)**2
     call sidm_velocity_cross_section('yukawa_born',sigma0,v0,0.0d0,v,stot)
     call check(stot,sigma0/(1.0d0+r2),1.0d-14,'born total')
     eps2=2.0d0*v0**2/max(v**2,1.0d0)
     mean=0.0d0
     do i=1,nq
        u=(dble(i)-0.5d0)/dble(nq)
        call sidm_sample_rutherford_cosine(u,eps2,c)
        mean=mean+(1.0d0-c)
     end do
     mean=mean/dble(nq)
     st_code=stot*mean
     if(r2<1.0d-2) then
        x=r2; st_ref=sigma0*(1.0d0-4.0d0*x/3.0d0+1.5d0*x*x)
     else
        st_ref=2.0d0*sigma0/r2**2*(log(1.0d0+r2)-r2/(1.0d0+r2))
     end if
     call check(st_code,st_ref,2.0d-4,'born transfer')
     print '(A,F8.2,3ES14.6)','R, sigma_tot, sigma_T(code), sigma_T(Born)=',rr(k),stot,st_code,st_ref
  end do
  v=250.0d0
  call sidm_velocity_cross_section('constant',sigma0,v0,0.0d0,v,stot)
  call check(stot,sigma0,0.0d0,'constant')
  call sidm_velocity_cross_section('yukawa',sigma0,v0,0.0d0,v,stot)
  call check(stot,sigma0/(1.0d0+(v/v0)**2)**2,0.0d0,'legacy yukawa')
  call sidm_velocity_cross_section('power_law',sigma0,v0,-2.0d0,v,stot)
  call check(stot,sigma0*(v/v0)**(-2.0d0),0.0d0,'power_law')
  call sidm_velocity_cross_section('power_law',sigma0,v0,-2.0d0,0.5d0,stot)
  call check(stot,min(sigma0*(1.0d0/v0)**(-2.0d0),1.0d4*sigma0),0.0d0,'power_law floor+cap')
  ! [MACRO] Eq. (5) sigma_eff table against independent scipy quadrature (sigma0=3, v0=100)
  call sidm_sigma_eff('constant',sigma0,v0,0.0d0,123.0d0,stot)
  call check(stot,sigma0,0.0d0,'sigma_eff constant')
  call seff_case(0.05d0,2.999988000054d0)
  call seff_case(1.0d0,2.995208622388d0)
  call seff_case(10.0d0,2.591568689071d0)
  call seff_case(70.71d0,2.882805374477d-1)
  call seff_case(100.0d0,1.267700261324d-1)
  call seff_case(707.1d0,2.830245322237d-4)
  call seff_case(3000.0d0,1.531477048566d-6)
  ! Ramos et al. Fig. 3 benchmark: w=40 km/s, v_cir=40 km/s (v1D=v_cir/sqrt2)
  call sidm_sigma_eff('yukawa_born',1.0d0,40.0d0,0.0d0,40.0d0/sqrt(2.0d0),stot)
  call check(stot,9.609148718139891d-2,2.0d-4,'Ramos Fig.3 sigma_eff/sigma0')
  call sidm_transfer_cross_section('yukawa_born',1.0d0,40.0d0,0.0d0,40.0d0,stot)
  call check(stot,0.3862943611198906d0,1.0d-12,'sigma_T(v_cir)/sigma0')
  ! power law n=-2 has the closed form sigma0 v0^2/(8 v1D^2)
  call sidm_sigma_eff('power_law',sigma0,v0,-2.0d0,30.0d0,stot)
  call check(stot,4.166666613090287d0,2.0d-4,'power_law sigma_eff')
  if(nfail>0) then
     print '(A,I0)','FAIL count=',nfail; stop 1
  end if
  print '(A)','yukawa_born consistency, legacy laws and Eq.(5) sigma_eff: PASS'
contains
  subroutine seff_case(v1d,ref)
    real(dp),intent(in)::v1d,ref
    real(dp)::val
    call sidm_sigma_eff('yukawa_born',sigma0,v0,0.0d0,v1d,val)
    call check(val,ref,2.0d-4,'yukawa_born sigma_eff')
    print '(A,F9.3,2ES16.8)','v1D, sigma_eff(code), sigma_eff(scipy)=',v1d,val,ref
  end subroutine seff_case
  subroutine check(a,b,rtol,what)
    real(dp),intent(in)::a,b,rtol
    character(len=*),intent(in)::what
    if(abs(a-b)>rtol*abs(b)) then
       print '(A,A,2ES22.14)','FAIL ',what,a,b; nfail=nfail+1
    end if
  end subroutine check
end program test_sidm_yukawa_born
