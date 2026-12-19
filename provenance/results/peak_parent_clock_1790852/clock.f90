module amr_parameters
 integer,parameter::dp=8
 logical,parameter::use_ede=.false.
 real(dp),parameter::omega_ede=0d0,z_ede=0d0,w_ede=0d0
end module
program clock
 implicit none
 real(8)::a(0:1000),h(0:1000),tau(0:1000),t(0:1000),om,ol
 integer i
 om=real(.0493017,8)
 ol=real(.9506983,8)
 call friedman(om,ol,1d0-ol-om,1d-6,real(.01,8),a,h,tau,t,1000,-1d0,0d0)
 do i=0,1000
    print '(4(ES26.17E3,1X))',a(i),h(i),tau(i),t(i)
 enddo
end program
subroutine clean_stop
 error stop 1
end subroutine
real(8) function f_de(a,w0,wa)
 real(8) a,w0,wa
 if(w0/=-1d0.or.wa/=0d0)error stop 2
 f_de=1d0
end function
real(8) function de_matfac(a)
 real(8) a
 de_matfac=1d0
end function
subroutine friedman(O_mat_0,O_vac_0,O_k_0,alpha,axp_min, &
     & axp_out,hexp_out,tau_out,t_out,ntable,w0_in,wa_in)
  use amr_parameters
  implicit none
  integer::ntable
  real(kind=8)::O_mat_0, O_vac_0, O_k_0
  real(kind=8)::alpha,axp_min
  real(kind=8)::w0_in, wa_in
  real(dp),dimension(0:ntable)::axp_out,hexp_out,tau_out,t_out
  ! ######################################################!
  ! This subroutine assumes that axp = 1 at z = 0 (today) !
  ! and that t and tau = 0 at z = 0 (today).              !
  ! axp is the expansion factor, hexp the Hubble constant !
  ! defined as hexp=1/axp*daxp/dtau, tau the conformal    !
  ! time, and t the look-back time, both in unit of 1/H0. !
  ! alpha is the required accuracy and axp_min is the     !
  ! starting expansion factor of the look-up table.       !
  ! ntable is the required size of the look-up table.     !
  ! ######################################################!
  real(kind=8)::axp_tau, axp_t
  real(kind=8)::axp_tau_pre, axp_t_pre
  real(kind=8)::dadtau, dadt
  real(kind=8)::dtau,dt
  real(kind=8)::tau,t
  integer::nstep,nout,nskip

  if( (O_mat_0+O_vac_0+O_k_0) .ne. 1.0D0 )then
     write(*,*)'Error: non-physical cosmological constants'
     write(*,*)'O_mat_0,O_vac_0,O_k_0=',O_mat_0,O_vac_0,O_k_0
     write(*,*)'The sum must be equal to 1.0, but '
     write(*,*)'O_mat_0+O_vac_0+O_k_0=',O_mat_0+O_vac_0+O_k_0
     call clean_stop
  end if

  axp_tau = 1.0D0
  axp_t = 1.0D0
  tau = 0.0D0
  t = 0.0D0
  nstep = 0
  
  do while ( (axp_tau .ge. axp_min) .or. (axp_t .ge. axp_min) ) 
     
     nstep = nstep + 1
     dtau = alpha * axp_tau / dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
     axp_tau_pre = axp_tau - dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dtau/2.d0
     axp_tau = axp_tau - dadtau(axp_tau_pre,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dtau
     tau = tau - dtau
     
     dt = alpha * axp_t / dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
     axp_t_pre = axp_t - dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dt/2.d0
     axp_t = axp_t - dadt(axp_t_pre,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dt
     t = t - dt
     
  end do

!  write(*,666)-t
  666 format(' Age of the Universe (in unit of 1/H0)=',1pe10.3)

  nskip=nstep/ntable
  
  axp_t = 1.d0
  t = 0.d0
  axp_tau = 1.d0
  tau = 0.d0
  nstep = 0
  nout=0
  t_out(nout)=t
  tau_out(nout)=tau
  axp_out(nout)=axp_tau
  hexp_out(nout)=dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)/axp_tau

  do while ( (axp_tau .ge. axp_min) .or. (axp_t .ge. axp_min) ) 
     
     nstep = nstep + 1
     dtau = alpha * axp_tau / dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
     axp_tau_pre = axp_tau - dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dtau/2.d0
     axp_tau = axp_tau - dadtau(axp_tau_pre,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dtau
     tau = tau - dtau

     dt = alpha * axp_t / dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
     axp_t_pre = axp_t - dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dt/2.d0
     axp_t = axp_t - dadt(axp_t_pre,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dt
     t = t - dt
     
     if(mod(nstep,nskip)==0)then
        nout=nout+1
        t_out(nout)=t
        tau_out(nout)=tau
        axp_out(nout)=axp_tau
        hexp_out(nout)=dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)/axp_tau
     end if

  end do
  t_out(ntable)=t
  tau_out(ntable)=tau
  axp_out(ntable)=axp_tau
  hexp_out(ntable)=dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)/axp_tau

end subroutine friedman

function dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
  use amr_parameters, only: dp, use_ede, omega_ede, z_ede, w_ede
  real(kind=8)::dadtau,axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in
  real(kind=8)::f_de, de_matfac, ede_term
  real(kind=8)::a_c_ede, pw_ede, e2std_c_ede
  dadtau = axp_tau*axp_tau*axp_tau *  &
       &   ( O_mat_0 * de_matfac(axp_tau) + &
       &     O_vac_0 * axp_tau*axp_tau*axp_tau * f_de(axp_tau,w0_in,wa_in) + &
       &     O_k_0   * axp_tau )
  ! Early Dark Energy (Poulin+19 fluid form): rho_EDE constant before
  ! a_c=1/(1+z_ede), dilutes as a^{-3(1+w_ede)} after. Normalisation:
  ! rho_EDE(a_c) = omega_ede * rho_std(a_c), i.e. omega_ede is the EDE
  ! fraction of the standard (m+DE+k) density at the injection epoch.
  ! ede_term = rho_EDE(a)/rho_crit0; (da/dtau)^2 needs a^6 * ede_term.
  if(use_ede .and. omega_ede > 0d0) then
     a_c_ede = 1d0 / (1d0 + z_ede)
     pw_ede = 3d0 * (1d0 + w_ede)
     e2std_c_ede = O_mat_0/a_c_ede**3 + O_vac_0*f_de(a_c_ede,w0_in,wa_in) &
          &      + O_k_0/a_c_ede**2
     ede_term = omega_ede * e2std_c_ede * 2d0/(1d0 + (axp_tau/a_c_ede)**pw_ede)
     dadtau = dadtau + axp_tau**6 * ede_term
  end if
  dadtau = sqrt(dadtau)
  return
end function dadtau

function dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
  use amr_parameters, only: dp, use_ede, omega_ede, z_ede, w_ede
  real(kind=8)::dadt,axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in
  real(kind=8)::f_de, de_matfac, ede_term
  real(kind=8)::a_c_ede, pw_ede, e2std_c_ede
  dadt   = (1.0D0/axp_t)* &
       &   ( O_mat_0 * de_matfac(axp_t) + &
       &     O_vac_0 * axp_t*axp_t*axp_t * f_de(axp_t,w0_in,wa_in) + &
       &     O_k_0   * axp_t )
  ! Early Dark Energy (Poulin+19 fluid form), same convention as dadtau:
  ! ede_term = rho_EDE(a)/rho_crit0; (da/dt)^2 needs a^2 * ede_term.
  if(use_ede .and. omega_ede > 0d0) then
     a_c_ede = 1d0 / (1d0 + z_ede)
     pw_ede = 3d0 * (1d0 + w_ede)
     e2std_c_ede = O_mat_0/a_c_ede**3 + O_vac_0*f_de(a_c_ede,w0_in,wa_in) &
          &      + O_k_0/a_c_ede**2
     ede_term = omega_ede * e2std_c_ede * 2d0/(1d0 + (axp_t/a_c_ede)**pw_ede)
     dadt = dadt + axp_t*axp_t * ede_term
  end if
  dadt = sqrt(dadt)
  return
end function dadt
