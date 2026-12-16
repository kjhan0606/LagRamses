! The frozen test constructs leaf data explicitly and never invokes the native builder.
module amr_parameters
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer,parameter::dp=real64,twotondim=8,ndim=3,amr_block_size=16
  integer::nx=1,ny=1,nz=1,nlevelmax=4,levelmin=3
  real(dp)::boxlen=1d0
  logical::simple_boundary=.false.
end module

module amr_commons
  use amr_parameters
  implicit none
  integer::ncoarse=1,ncpu=1
  integer,allocatable::son(:)
  real(dp),allocatable::xg(:,:)
  type active_t
     integer :: ngrid=0
     integer,allocatable::igrid(:)
  end type
  type(active_t)::active(4)
end module
