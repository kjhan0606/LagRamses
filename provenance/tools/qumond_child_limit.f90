! Eight equal-volume Euler children, positive density and conservative input slopes.
! Retain child densities and tracers. The low-order state has the parent velocity
! and specific total energy. Its mean is the parent at the original mean density.
pure subroutine qumond_child_limit(parent,child,theta,ok)
  use iso_fortran_env, only: dp => real64
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  real(dp),intent(in)::parent(5)
  real(dp),intent(inout)::child(8,5)
  real(dp),intent(out)::theta
  logical,intent(out)::ok
  real(dp)::base(8,4),trial(8,4),scale(5)
  integer::j,k
  ok=.false.
  theta=1._dp
  if (.not.all(ieee_is_finite(parent)).or..not.all(ieee_is_finite(child))) return
  if (parent(1)<=0.or.minval(child(:,1))<=0) return
  if (.not.admissible(parent(1),parent(2:5))) return
  scale=max(abs(parent),maxval(abs(child),dim=1))
  if (any(abs(sum(child,dim=1)/8-parent)>128*epsilon(theta)*scale)) return
  if (valid(child(:,2:5))) then
     ok=.true.
     return
  endif
  do j=1,8
     base(j,:)=parent(2:5)*(child(j,1)/parent(1))
  enddo
  if (.not.valid(base)) return
  do k=1,54
     theta=theta/2
     if (k==54) theta=0
     trial=base+theta*(child(:,2:5)-base)
     if (.not.valid(trial)) cycle
     if (any(abs(sum(trial,dim=1)/8-parent(2:5))>256*epsilon(theta)*scale(2:5))) return
     child(:,2:5)=trial
     ok=.true.
     return
  enddo
contains
  pure logical function admissible(rho,v)
    real(dp),intent(in)::rho,v(4)
    real(dp)::kin
    kin=0.5_dp*sum(v(1:3)**2)/rho
    admissible=ieee_is_finite(v(4)).and.v(4)-kin>128*epsilon(rho)*abs(v(4))
  end function
  pure logical function valid(v)
    real(dp),intent(in)::v(8,4)
    integer::i
    valid=.false.
    do i=1,8
       if (.not.admissible(child(i,1),v(i,:))) return
    enddo
    valid=.true.
  end function
end subroutine
