! Read-only thermal diagnostics on the unmodified Group 434 trajectory.
! Compare two evaluations of the work for the same first momentum kick.
subroutine measure_work(lev) bind(C,name="__wrap_set_uold_")
  use iso_c_binding, only: c_int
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
  integer::j,k,i,s,counts(6,2)
  real(dp)::rho,h(3),dp0(3),p(3),p1(3),total,raw,alternate,work,committed
  real(dp)::native_work,diff,sums(5,2),v,err(2),minima(3,2),scale
  real(dp),allocatable::expected(:,:,:)
  if(pressure_fix.or.eeos_poly_coeff>0d0.or..not.poisson.or.use_mond)error stop 51
  if(nvar/=18.or.nener/=0.or.ndim/=3.or.ncpu/=8.or.lev<8.or.lev>13)error stop 52
  if(numbtot(1,lev)==0)then
     call original(lev)
     return
  endif
  allocate(expected(4,twotondim,active(lev)%ngrid))
  counts=0
  sums=0d0
  err=0d0
  minima=huge(1d0)
  v=(boxlen*0.5d0**lev)**3
  do j=1,active(lev)%ngrid
     do k=1,twotondim
        i=ICELL_OF(active(lev)%igrid(j),k)
        if(son(i)/=0)cycle
        if(.not.all(ieee_is_finite([unew(i,1:5),uold(i,1:5),unew(i,18),f(i,1:3)])))error stop 53
        if(min(uold(i,1),unew(i,1))<=smallr)error stop 54
        s=1
        rho=unew(i,1)
        if(unew(i,18)>rar_birth_cut*rho)s=2
        p=unew(i,2:4)
        total=unew(i,5)
        h=0.5d0*dtnew(lev)*f(i,1:3)
        dp0=uold(i,1)*h
        p1=p+dp0
        raw=total-0.5d0*sum(p**2)/rho
        native_work=dot_product(p+0.5d0*dp0,dp0)/rho
        work=dot_product(uold(i,2:4)+0.5d0*dp0,h)
        alternate=total+work-0.5d0*sum(p1**2)/rho
        diff=work-native_work
        expected(1:3,k,j)=p1
        expected(4,k,j)=total+native_work
        if(.not.all(ieee_is_finite([raw,alternate,work,native_work])))error stop 55
        counts(1,s)=counts(1,s)+1
        if(raw<=0d0)counts(2,s)=counts(2,s)+1
        if(alternate<=0d0)counts(3,s)=counts(3,s)+1
        if(raw<=0d0.and.alternate>0d0)counts(4,s)=counts(4,s)+1
        if(raw>0d0.and.alternate<=0d0)counts(5,s)=counts(5,s)+1
        minima(1:2,s)=min(minima(1:2,s),[raw,alternate])
        sums(:,s)=sums(:,s)+v*[native_work,work,diff,abs(diff),raw]
     enddo
  enddo
  call original(lev)
  do j=1,active(lev)%ngrid
     do k=1,twotondim
        i=ICELL_OF(active(lev)%igrid(j),k)
        if(son(i)/=0)cycle
        if(.not.all(ieee_is_finite(uold(i,1:5))).or.uold(i,1)<=smallr)error stop 56
        if(any(uold(i,1:18)/=unew(i,1:18)))error stop 57
        s=1
        if(uold(i,18)>rar_birth_cut*uold(i,1))s=2
        committed=uold(i,5)-0.5d0*sum(uold(i,2:4)**2)/uold(i,1)
        if(.not.ieee_is_finite(committed))error stop 58
        if(committed<=0d0)counts(6,s)=counts(6,s)+1
        minima(3,s)=min(minima(3,s),committed)
        scale=max(tiny(1d0),maxval(abs(uold(i,2:4))),uold(i,1)*dtnew(lev)*maxval(abs(f(i,1:3))))
        err(1)=max(err(1),maxval(abs(expected(1:3,k,j)-uold(i,2:4)))/scale)
        scale=max(tiny(1d0),abs(uold(i,5)),abs(committed),uold(i,1)*dtnew(lev)**2*sum(f(i,1:3)**2))
        err(2)=max(err(2),abs(expected(4,k,j)-uold(i,5))/scale)
     enddo
  enddo
  deallocate(expected)
  if(maxval(err)>1.d-10)error stop 59
  do s=1,2
     if(counts(1,s)==0)minima(:,s)=0
     write(*,'(A,10(1x,I0),10(1x,ES25.16E3))') 'G434_WORK_V1',nstep_coarse,lev,myid,s,counts(:,s),minima(:,s),sums(:,s),err
  enddo
end subroutine
