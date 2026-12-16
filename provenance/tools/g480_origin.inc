subroutine rar_energy_origin(ilevel,dx,first)
  use amr_commons
  use hydro_commons
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  include 'mpif.h'
  integer,intent(in)::ilevel
  real(dp),intent(in)::dx
  logical,intent(in)::first
  integer::i,j,k,l,gid,ier,n,region
  integer(kind=8)::cnt(10,2),tot(10,2)
  real(dp)::rho,ke,pre,flux,kicked,accepted,change,sums(8,2),all_sums(8,2)
  real(dp),allocatable,save::snapshot(:,:)
  integer,allocatable,save::ids(:)
  character(len=8)::switch
  call get_environment_variable('RAR_PRESSURE_RECEIPT',switch,status=ier)
  if(ier/=0.or.trim(switch)/='1')return
  if(ndim/=3.or.nvar/=18.or.nener/=0.or.beta_fix/=0d0.or..not.pressure_fix) &
       error stop 'Unsupported energy origin configuration'
  n=active(ilevel)%ngrid*twotondim
  if(first)then
     if(allocated(snapshot))error stop 'Nested energy census'
     allocate(snapshot(2,n),ids(n))
     ids=0
  else
     if(.not.allocated(snapshot))error stop 'Missing energy census'
     if(size(ids)/=n)error stop 'Changed active grid count'
  endif
  cnt=0
  sums=0d0
  do j=1,twotondim
     do i=1,active(ilevel)%ngrid
        gid=active(ilevel)%igrid(i)
        k=ICELL_OF(gid,j)
        l=(j-1)*active(ilevel)%ngrid+i
        if(son(k)/=0)then
           if(ids(l)/=0)error stop 'Leaf disappeared'
           cycle
        endif
        rho=max(unew(k,1),smallr)
        ke=0.5d0*rho*sum((unew(k,2:4)/rho)**2)
        if(first)then
           ids(l)=k
           snapshot(2,l)=unew(k,5)-ke
           rho=max(uold(k,1),smallr)
           snapshot(1,l)=uold(k,5)-0.5d0*rho*sum((uold(k,2:4)/rho)**2)
           cycle
        endif
        if(ids(l)/=k)error stop 'Leaf identity changed'
        pre=snapshot(1,l)
        flux=snapshot(2,l)
        kicked=unew(k,5)-ke
        accepted=uold(k,5)-ke
        change=uold(k,5)-unew(k,5)
        region=merge(2,1,unew(k,18)>0.5d0*rho)
        associate(c=>cnt(:,region),s=>sums(:,region))
          c(1)=c(1)+1
          if(pre<=0)c(2)=c(2)+1
          if(flux<=0)c(3)=c(3)+1
          if(kicked<=0)c(4)=c(4)+1
          if(accepted<=0)c(5)=c(5)+1
          if(pre>0.and.flux<=0)c(6)=c(6)+1
          if(flux>0.and.kicked<=0)c(7)=c(7)+1
          if(flux<=0.and.kicked>0)c(8)=c(8)+1
          if(change/=0)c(9)=c(9)+1
          if(.not.all(ieee_is_finite([pre,flux,kicked,accepted,change,rho,unew(k,18)])) &
               .or.unew(k,1)<=0.or.uold(k,1)<=0)c(10)=c(10)+1
          s=s+[abs(pre),abs(flux),abs(kicked-flux),abs(change),rho, &
               merge(rho,0d0,change/=0d0),max(0d0,-flux),max(0d0,-kicked)]
        end associate
     end do
  end do
  if(first)return
  deallocate(snapshot,ids)
  sums=sums*dx**3
  call MPI_ALLREDUCE(cnt,tot,20,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ier)
  if(ier/=MPI_SUCCESS)error stop 'Energy count reduction failed'
  call MPI_ALLREDUCE(sums,all_sums,16,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ier)
  if(ier/=MPI_SUCCESS)error stop 'Energy sum reduction failed'
  if(myid==1)then
     do region=1,2
        write(*,'(A,3(1X,I0),1X,ES24.16E3,10(1X,I0),8(1X,ES24.16E3))') &
             'RAR_ORIGIN_V1',nstep_coarse,ilevel,region,t,tot(:,region),all_sums(:,region)
     enddo
  endif
end subroutine rar_energy_origin
