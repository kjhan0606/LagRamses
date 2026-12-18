
subroutine peak_eint_stage(ilevel,stage)
  use amr_commons
  use hydro_commons
  use poisson_commons, only: f
  use ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel,stage
  integer::i,j,c,n,bad,worst
  real(dp)::state(5),e,low,deficit,h(3)
  n=0; bad=0; low=huge(1d0); deficit=0d0; worst=0
  do i=1,active(ilevel)%ngrid
     do j=1,twotondim
        c=ICELL_OF(active(ilevel)%igrid(i),j)
        if(son(c)/=0)cycle
        if(stage==1.or.stage==2)then
           state=unew(c,1:5)
        else
           state=uold(c,1:5)
        endif
        ! Stage 2 evaluates old-state half-kick work without writing to the solver.
        if(stage==2)then
           h=0.5d0*dtnew(ilevel)*f(c,1:3)
           state(5)=state(5)+dot_product(h,uold(c,2:4))+0.5d0*uold(c,1)*sum(h*h)
           state(2:4)=state(2:4)+uold(c,1)*h
        endif
        if(.not.all(ieee_is_finite(state)).or.state(1)<=0d0)error stop "invalid gas state"
        e=state(5)-0.5d0*sum(state(2:4)**2)/state(1)
        if(.not.ieee_is_finite(e))error stop "nonfinite eint"
        n=n+1
        if(e<low)then
           low=e; worst=c
        endif
        if(e<0d0)then
           bad=bad+1; deficit=deficit-e
        endif
     enddo
  enddo
  write(*,'(A,7(1X,I0),2(1X,ES25.16E3))') 'PEAK_EINT_STAGE',myid,nstep_coarse,ilevel,stage,n,bad,worst,low,deficit
end subroutine peak_eint_stage
