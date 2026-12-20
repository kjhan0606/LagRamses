! Passive linker wrapper for the eight-step Group 434 diagnostic only.
! The original set_uold updates unew for gravity and PdV before copying
! it into uold. For beta_fix=0 the dual energy branch replaces E only.
subroutine audit_uold(ilevel) bind(C,name="__wrap_set_uold_")
  use iso_c_binding, only: c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use amr_commons
  use hydro_commons
#include "amr_index.h"
  implicit none
  integer(c_int), intent(in) :: ilevel
  interface
     subroutine original(lev) bind(C,name="__real_set_uold_")
       import c_int
       integer(c_int), intent(in) :: lev
     end subroutine
  end interface
  integer :: j,k,i,slot
  integer :: counts(7,2)
  real(dp) :: sums(6,2),rho,ekin,before,after,delta,volume,vel(3)
  if(.not.pressure_fix.or.beta_fix/=0d0.or.eeos_poly_coeff>0d0)error stop 41
  if(nvar/=18.or.nener/=0.or.ndim/=3.or.ncpu/=8)error stop 42
  call original(ilevel)
  if(numbtot(1,ilevel)==0)return
  counts=0
  sums=0d0
  volume=(boxlen*0.5d0**ilevel)**3
  do j=1,active(ilevel)%ngrid
     do k=1,twotondim
        i=ICELL_OF(active(ilevel)%igrid(j),k)
        if(son(i)/=0)cycle
        rho=unew(i,1)
        if(.not.all(ieee_is_finite(unew(i,1:5))).or.rho<=smallr)error stop 43
        if(.not.ieee_is_finite(uold(i,5)).or..not.ieee_is_finite(uold(i,18)))error stop 44
        if(any(uold(i,1:4)/=unew(i,1:4)).or.any(uold(i,6:18)/=unew(i,6:18)))error stop 45
        vel=unew(i,2:4)/rho
        ekin=0.5d0*rho*sum(vel**2)
        before=unew(i,5)-ekin
        after=uold(i,5)-ekin
        delta=uold(i,5)-unew(i,5)
        slot=1
        if(uold(i,18)>rar_birth_cut*rho)slot=2
        counts(1,slot)=counts(1,slot)+1
        if(before<=0d0)counts(2,slot)=counts(2,slot)+1
        if(after<=0d0)counts(3,slot)=counts(3,slot)+1
        if(delta/=0d0)then
           counts(4,slot)=counts(4,slot)+1
           if(before>0d0)counts(5,slot)=counts(5,slot)+1
           if(abs(after-enew(i))>128*epsilon(1d0)*max(abs(ekin),abs(after)))error stop 46
        endif
        if(before<0d0.and.delta==0d0)counts(6,slot)=counts(6,slot)+1
        if(delta<0d0)counts(7,slot)=counts(7,slot)+1
        sums(:,slot)=sums(:,slot)+volume*[rho,before,after,delta,abs(delta),abs(before)]
     enddo
  enddo
  do slot=1,2
     write(*,'(A,11(1x,I0),6(1x,ES25.16E3))') 'G434_DUAL_V1',nstep_coarse,ilevel,myid,slot,counts(:,slot),sums(:,slot)
  enddo
end subroutine
