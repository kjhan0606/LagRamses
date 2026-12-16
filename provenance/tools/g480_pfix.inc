subroutine rar_pressure_receipt(ilevel,dx)
  use amr_commons
  use hydro_commons
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  include 'mpif.h'
  integer,intent(in)::ilevel
  real(dp),intent(in)::dx
  integer::i,j,k,gid,ier
  integer(kind=8)::cnt(5),tot(5)
  real(dp)::rho,ke,old_e,new_e,delta_e,sums(5),all_sums(5)
  character(len=8)::switch
  call get_environment_variable('RAR_PRESSURE_RECEIPT',switch,status=ier)
  if(ier/=0.or.trim(switch)/='1')return
  if(.not.pressure_fix.or.eeos_poly_coeff>0d0.or.ndim/=3.or.nener/=0) &
       error stop 'Unsupported pressure audit configuration'
  cnt=0
  sums=0d0
  do j=1,twotondim
     do i=1,active(ilevel)%ngrid
        gid=active(ilevel)%igrid(i)
        k=ICELL_OF(gid,j)
        if(son(k)/=0)cycle
        cnt(1)=cnt(1)+1
        rho=max(unew(k,1),smallr)
        ke=0.5d0*rho*sum((unew(k,2:4)/rho)**2)
        old_e=unew(k,5)-ke
        new_e=uold(k,5)-ke
        delta_e=uold(k,5)-unew(k,5)
        if(.not.all(ieee_is_finite([rho,ke,old_e,new_e,delta_e])))cnt(5)=cnt(5)+1
        if(delta_e/=0d0)cnt(2)=cnt(2)+1
        if(old_e<=0d0)cnt(3)=cnt(3)+1
        if(new_e<=0d0)cnt(4)=cnt(4)+1
        sums=sums+[max(delta_e,0d0),max(-delta_e,0d0),old_e,new_e,abs(old_e)]
     end do
  end do
  sums=sums*dx**3
  call MPI_ALLREDUCE(cnt,tot,5,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ier)
  if(ier/=MPI_SUCCESS)error stop 'Pressure census failed'
  call MPI_ALLREDUCE(sums,all_sums,5,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ier)
  if(ier/=MPI_SUCCESS)error stop 'Pressure sum failed'
  if(myid==1)write(*,'(A,2(1X,I0),1X,ES24.16E3,5(1X,I0),5(1X,ES24.16E3))') &
       'RAR_PRESSURE_V1',nstep_coarse,ilevel,t,tot,all_sums
end subroutine rar_pressure_receipt
