! Diagnostic only. Identify a remote L14 subface for one forced LLF test.
module astra_live
  use amr_commons
  use hydro_commons
  use poisson_commons, only: f
  use morton_hash, only: morton_nbor_grid,morton_nbor_cell
  use peak_face_kernel, only: kick,internal,limit_face
  use peak_reflux, only: interface_flux
  use ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  private
  public :: live_select,live_faces,live_check
  integer :: src=0,dst=0,target(3),pick(3)=0,receiver(13:14)=0,ghost=0,unit
  integer(8) :: counts(5,8:14)=0
  real(dp) :: cross(18)=0,local(18,13:14)=0,peak(8:14)=0
contains
  function xyz(c,lev)
    integer :: c,lev,xyz(3),j
    j=ICHILD_OF(c)-1
    xyz=nint(xg(IGRID_OF(c),:)*2**lev)-1+[ibits(j,0,1),ibits(j,1,1),ibits(j,2,1)]
  end function

  subroutine live_select()
    include 'mpif.h'
    logical,allocatable :: remote(:)
    integer :: g,i,r,h,b,err,proposal
    character(60) :: filename
    if(src/=0.or.nstep_coarse/=0.or.nvar/=18.or.nener/=0.or.pressure_fix.or.eeos_poly_coeff>0)error stop 'contract'
    if(.not.poisson.or.abs(gamma-5.d0/3)>1.d-13.or.levelmin/=8.or.numbtot(1,15)/=0)error stop 'mesh'
    write(filename,'("live.",I3.3)')myid
    open(newunit=unit,file=filename,status='new')
    allocate(remote(ngridmax))
    remote=.false.
    do r=1,ncpu
       do i=1,reception(r,13)%ngrid
          remote(reception(r,13)%igrid(i))=.true.
       enddo
    enddo
    proposal=ncpu+1
    search: do i=1,active(14)%ngrid
       g=active(14)%igrid(i)
       do h=1,6
          if(morton_nbor_grid(g,14,h)/=0)cycle
          b=morton_nbor_cell(g,14,h)
          if(b<=0)error stop 'parent missing'
          if(.not.remote(IGRID_OF(b)))cycle
          target=xyz(b,13)
          proposal=myid
          ghost=b
          pick=[g,(h+1)/2,2-mod(h,2)]
          exit search
       enddo
    enddo search
    deallocate(remote)
    call MPI_ALLREDUCE(proposal,src,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,err)
    if(err/=0.or.src>ncpu)error stop 'no remote face'
    if(myid/=src)ghost=0
    call MPI_BCAST(target,3,MPI_INTEGER,src-1,MPI_COMM_WORLD,err)
    if(err/=0)error stop 'target'
    proposal=0
    do i=1,active(13)%ngrid
       g=active(13)%igrid(i)
       if(any(nint(xg(g,:)*8192)/=2*(target/2)+1))cycle
       b=1+mod(target(1),2)+2*mod(target(2),2)+4*mod(target(3),2)
       receiver(13)=ICELL_OF(g,b)
       proposal=myid
    enddo
    call MPI_ALLREDUCE(proposal,dst,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,err)
    if(err/=0.or.dst==src.or.dst<1.or.dst>ncpu)error stop 'owner'
    write(unit,*)'target',src,dst,target
  end subroutine
#include "faces.inc"
#include "checks.inc"
end module
