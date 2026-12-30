! Use the same cosmological table and precision as init_time.kjhan.f90.
program g451_q4_clock
  use amr_parameters, only: dp,omega_m,omega_l,omega_k,w0,wa,use_ede,use_chaplygin,use_rvm
  implicit none
  integer,parameter :: bins=1000
  real(dp) :: a(0:bins),hexp(0:bins),tau(0:bins),proper(0:bins),amin
  integer :: i
  read(*,*) omega_m,omega_l,omega_k,amin
  if (w0/=-1.d0.or.wa/=0.d0.or.use_ede.or.use_chaplygin.or.use_rvm) error stop 1
  if (amin<=0.d0.or.amin>=0.02d0) error stop 2
  call friedman(omega_m,omega_l,omega_k,1.d-6,amin,a,hexp,tau,proper,bins,w0,wa)
  do i=0,bins
     write(*,'(3(ES27.18E3,1X))') a(i),tau(i),proper(i)
  enddo
end program g451_q4_clock
