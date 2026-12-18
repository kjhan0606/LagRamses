module amr_commons
  implicit none
  integer,parameter::dp=kind(1.d0),ndim=3,nener=0,twotondim=8,levelmin=8,nlevelmax=9
  integer::son(8)=0,numbtot(1,9)=0,icoarse_max=0,icoarse_min=0,nstep_coarse=310,myid=13
  real(dp)::boxlen=1d0,dtnew(9)=0.085d0
  type mesh
    integer::ngrid=1,igrid(1)=1
  end type
  type(mesh)::active(9)
end module
module hydro_commons
  use amr_commons
  real(dp)::uold(8,5)=0,unew(8,5)=0,gamma=5d0/3,smallc=1d-10
  logical::pressure_fix=.false.
  character(4)::riemann="hllc"
  integer::slope_type=2
end module
module poisson_commons
  use amr_commons
  real(dp)::f(8,3)=0
end module
subroutine clean_stop
  error stop
end subroutine
program fixture
  use hydro_commons
  uold(:,1)=1
  uold(:,5)=1
  unew=uold
  unew(3,5)=-2
  unew(6,5)=-1
  call qumond_transport_work_shadow(8,0)
  call qumond_transport_work_shadow(8,1)
end program
