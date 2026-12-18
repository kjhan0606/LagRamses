
! Diagnostic only. In this fixed-grid build set_uold applies one half kick,
! then copies all variables. Preserve that copy and replace only its kick.
subroutine peak_work_kick(ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons, only: f
  use ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel
  integer::i,j,c
  real(dp)::h(3),impulse(3),work,total(4)
  if(ilevel/=8.or.levelmin/=8.or.nlevelmax/=8.or.ndim/=3.or.nener/=0.or.nvar/=18)error stop 'wrong mesh'
  if(pressure_fix.or.eeos_poly_coeff>0d0.or..not.poisson)error stop 'wrong source'
  total=0d0
  do i=1,active(ilevel)%ngrid
     do j=1,twotondim
        c=ICELL_OF(active(ilevel)%igrid(i),j)
        if(son(c)/=0.or.min(uold(c,1),unew(c,1))<=smallr)error stop 'invalid work state'
        h=0.5d0*dtnew(ilevel)*f(c,1:3)
        impulse=uold(c,1)*h
        work=dot_product(h,uold(c,2:4)+0.5d0*impulse)
        unew(c,5)=unew(c,5)+work
        unew(c,2:4)=unew(c,2:4)+impulse
        total(1:3)=total(1:3)+impulse
        total(4)=total(4)+work
     enddo
  enddo
  if(.not.all(ieee_is_finite(total)))error stop 'invalid work sum'
  write(*,'(A,2(1X,I0),4(1X,ES25.16E3))') 'PEAK_WORK',myid,nstep_coarse,total
end subroutine peak_work_kick
