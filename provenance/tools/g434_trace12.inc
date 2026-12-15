
! Diagnostics only. Single-thread, 3D, 18-variable trace of coarse step 12.
subroutine rar_eint_trace12(stage,ilevel)
  use amr_commons
  use hydro_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::stage,ilevel
  real(dp),allocatable,save::trace(:,:,:)
  integer,allocatable,save::ids(:,:)
  integer,save::previous=0
  integer::i,ind,ig,ic,k,ng,j,unit,selected
  real(dp)::d,p(3),etot,ek,dx,offset(3),pos(3),vals(6),cut,mask
  character(len=64)::filename
  if(stage/=previous+1.or..not.pressure_fix.or.ivar_refine/=18)error stop 71
  previous=stage
  ng=active(ilevel)%ngrid
  if(stage==1)then
     allocate(trace(6,6,8*ng),ids(8,ng))
  endif
  if(ng/=size(ids,2))error stop 72
  dx=0.5d0**ilevel
  selected=0
  if(stage==6)then
     write(filename,'("trace12_",I4.4,".txt")')myid
     open(newunit=unit,file=filename,status='new',action='write')
     write(unit,'(A)')'# rank cell grid octant phase x y z density total kinetic internal dual threshold mask'
  endif
  do i=1,ng
     ig=active(ilevel)%igrid(i)
     do ind=1,8
        ic=ICELL_OF(ig,ind)
        if(stage==1)ids(ind,i)=ic
        if(ids(ind,i)/=ic)error stop 73
        if(son(ic)/=0)cycle
        k=8*(i-1)+ind
        if(stage<=3)then
           d=unew(ic,1)
           p=unew(ic,2:4)
           etot=unew(ic,5)
        else
           d=uold(ic,1)
           p=uold(ic,2:4)
           etot=uold(ic,5)
        endif
        if(d<=0d0)error stop 74
        ek=0.5d0*d*sum((p/d)**2)
        cut=beta_fix*d*max(abs(divu(ic))*dx/dtnew(ilevel),3d0*hexp*dx)**2
        vals=(/d,etot,ek,etot-ek,enew(ic),cut/)
        trace(:,stage,k)=vals
        if(stage/=6)cycle
        if(minval(trace(4,4:6,k))>0d0)cycle
        selected=selected+1
        if(selected>4096)error stop 75
        do j=1,3
           offset(j)=real(ibits(ind-1,j-1,1),dp)-0.5d0
        enddo
        pos=xg(ig,1:3)+dx*offset-real((/icoarse_min,jcoarse_min,kcoarse_min/),dp)
        mask=uold(ic,18)/d
        do j=1,6
           write(unit,'(5(I0,1X),10(ES25.16E3,1X))')myid,ic,ig,ind,j,pos,trace(:,j,k),mask
        enddo
     enddo
  enddo
  if(stage==6)then
     close(unit)
     write(*,*)'RAR_TRACE12_V1',myid,selected
     deallocate(trace,ids)
  endif
end subroutine rar_eint_trace12
