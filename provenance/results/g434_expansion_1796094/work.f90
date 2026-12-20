! Observe the native set_uold call without replacing its physics.
! Keep the worst leaf after transport in each local level, even on MPI abort.
subroutine observe_qwork(lev) bind(C,name="__wrap_set_uold_")
  use iso_c_binding, only: c_int
  use iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use amr_commons
  use hydro_commons
  use poisson_commons, only: f
#include "amr_index.h"
  implicit none
  integer(c_int),intent(in)::lev
  interface
     subroutine original(level) bind(C,name="__real_set_uold_")
       import c_int
       integer(c_int),intent(in)::level
     end subroutine
  end interface
  integer::target(3),xyz_idx(3),hits
  real(dp)::tracked(10)
  integer::j,k,i,g,d,idx,n,bad_old,bad_flux,bad_kick,post_idx
  real(dp)::rho,e0,e1,e2,minimum,lo2,h(3),kick(3),q(5),pre(5),post(5),x(3)
  real(dp)::mask_fraction,initial,alternate,final,delta,scale,err,energy
  if(pressure_fix.or.eeos_poly_coeff>0d0.or..not.poisson.or..not.use_mond)error stop 51
  if(nvar/=18.or.nener/=0.or.ndim/=3.or.ncpu/=16.or.lev<8.or.lev>13)error stop 52
  if(numbtot(1,lev)==0)then
     call original(lev)
     return
  endif
  ! Track the fixed coordinates even when the minimum moves to a different cell.
  if(nstep_coarse>=276.and.(lev==12.or.lev==13))call patch_observe(lev)
  if(nstep_coarse>=276.and.lev==12)call collect_expansion()
  hits=0
  target=[1920,2036,1914]
  if(nstep_coarse==0.and.lev==8)target=127 ! two-cell build fixture
  n=0;bad_old=0;bad_flux=0;bad_kick=0;idx=0;post_idx=0
  minimum=huge(1d0);lo2=huge(1d0)
  do j=1,active(lev)%ngrid
     g=active(lev)%igrid(j)
     do k=1,twotondim
        i=ICELL_OF(g,k)
        if(son(i)/=0)cycle
        rho=unew(i,1)
        if(min(rho,uold(i,1))<=smallr)error stop 53
        e0=uold(i,5)-.5d0*sum(uold(i,2:4)**2)/uold(i,1)
        e1=unew(i,5)-.5d0*sum(unew(i,2:4)**2)/rho
        if(.not.all(ieee_is_finite([e0,e1,rho,unew(i,18)])))error stop 54
        n=n+1
        if(e0<=0d0)bad_old=bad_old+1
        if(e1<=0d0)bad_flux=bad_flux+1
        if(lev==12.or.(nstep_coarse==0.and.lev==8))then
           do d=1,3
              xyz_idx(d)=nint(xg(g,d)*2**lev)+ibits(k-1,d-1,1)-1
           enddo
           if(all(xyz_idx==target))then
              hits=hits+1
              tracked(1:5)=uold(i,1:5)
              tracked(6:10)=unew(i,1:5)
           endif
        endif
        if(e1>=minimum)cycle
        idx=i;minimum=e1;initial=e0
        q=uold(i,1:5);pre=unew(i,1:5);mask_fraction=unew(i,18)/rho
        h=.5d0*dtnew(lev)*f(i,1:3)
        do d=1,3
           x(d)=boxlen*(xg(g,d)+(real(ibits(k-1,d-1,1),dp)-.5d0)*.5d0**lev)
        enddo
     enddo
  enddo
  call original(lev)
  if(n==0)return
  do j=1,active(lev)%ngrid
     g=active(lev)%igrid(j)
     do k=1,twotondim
        i=ICELL_OF(g,k)
        if(son(i)/=0)cycle
        e2=uold(i,5)-.5d0*sum(uold(i,2:4)**2)/uold(i,1)
        if(.not.ieee_is_finite(e2))error stop 55
        if(e2<=0d0)bad_kick=bad_kick+1
        if(e2<lo2)then
           post_idx=i;lo2=e2
        endif
     enddo
  enddo
  if(hits>1)error stop 58
  if(hits==1)then
     write(*,'(A,6(1x,I0),11(1x,ES25.16E3))') 'G434_TRACK_V1',nstep_coarse,lev,myid,target,aexp,tracked
  endif
  post=uold(idx,1:5)
  kick=q(1)*h
  energy=pre(5)+dot_product(pre(2:4)+.5d0*kick,kick)/pre(1)
  scale=max(abs(energy),abs(pre(5)),abs(minimum),tiny(1d0))
  err=max(abs(post(5)-energy)/scale,maxval(abs(post(2:4)-pre(2:4)-kick))/ &
          max(maxval(abs(pre(2:4))),maxval(abs(kick)),tiny(1d0)))
  if(post(1)/=pre(1).or.err>1d-10)error stop 56
  final=post(5)-.5d0*sum(post(2:4)**2)/post(1)
  ! Passive comparison only. The older work estimate never enters the state.
  delta=dot_product(q(2:4)+.5d0*kick,h)-dot_product(pre(2:4)+.5d0*kick,kick)/pre(1)
  alternate=minimum+delta
  if(.not.all(ieee_is_finite([x,h,err,alternate])))error stop 57
  write(*,'(A,9(1x,I0),29(1x,ES25.16E3))') 'G434_QWORK_V1',nstep_coarse,lev,myid,n,bad_old,bad_flux,bad_kick,idx,post_idx, &
       dtnew(lev),x,mask_fraction,initial,minimum,final,lo2,alternate,err,q,pre,post,h
  flush(output_unit)
end subroutine
