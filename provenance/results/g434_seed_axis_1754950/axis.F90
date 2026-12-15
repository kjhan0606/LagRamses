module amr_parameters
 implicit none
 integer,parameter::dp=kind(1.d0),twotondim=8,amr_block_size=1
 integer::rar_birth_level=1
 real(dp)::rar_birth_cut=.5_dp
contains
  pure logical function rar_birth_allowed(level,tracer,normalization)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer,intent(in)::level
    real(dp),intent(in)::tracer,normalization
    rar_birth_allowed=.false.
    if(level<rar_birth_level)return
    if(.not.ieee_is_finite(tracer).or..not.ieee_is_finite(normalization))return
    if(normalization<=0.0_dp)return
    rar_birth_allowed=tracer>rar_birth_cut*normalization
  end function rar_birth_allowed

  pure subroutine rar_seed_densities(scalars,old_density,new_density)
    ! Total metal is already primitive during sink creation. The eleven
    ! element densities and the zoom marker are still conservative.
    implicit none
    real(dp),intent(inout)::scalars(:)
    real(dp),intent(in)::old_density,new_density
    scalars=scalars*(new_density/old_density)
  end subroutine rar_seed_densities
end module
module amr_commons
 use amr_parameters
 implicit none
 type grid
    integer::ngrid=1,igrid(1)=1
 end type
 type(grid)::active(1)
 integer,parameter::ndim=3,nvector=1,ncoarse=0
 integer::numbtot(1,1)=1,icoarse_max=0,icoarse_min=0,jcoarse_min=0,kcoarse_min=0,flag2(8)
 logical::verbose=.false.
 real(dp)::boxlen=1
end module
module pm_commons
 use amr_parameters
 integer::numbp(1)=6,headp(1)=1,nextp(6)=[2,3,4,5,6,0],ptypep(6)=1,PTYPE_STAR=1
 real(dp)::mp(6),vp(6,3)
end module
module hydro_commons
end module
subroutine units(l,t,d,v,n,temp)
 implicit none
 real(8)::l,t,d,v,n,temp
 l=1;t=1;d=1;v=1d5;n=1;temp=1
end subroutine
subroutine kjhan_quenching(ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
#include "amr_index.h"
  implicit none
  integer::ilevel
  !------------------------------------------------------------------------
  ! This routine selects regions which are eligible for SMBH formation.
  ! It is based on a stellar density threshold and on a stellar velocity
  ! dispersion threshold.
  ! On exit, flag2 array is set to 0 for AGN sites and to 1 otherwise.
  !------------------------------------------------------------------------
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp)::dx,dx_loc,scale,vol_loc
  real(dp)::str_d,tot_m,ave_u,ave_v,ave_w,sig_u,sig_v,sig_w
  integer::igrid,jgrid,ipart,jpart,next_part,ind_cell,ind
  integer::i,ig,ip,npart1,npart2,icpu,nx_loc
  real(dp),dimension(1:3)::skip_loc
  integer,dimension(1:nvector)::ind_grid,ind_part,ind_grid_part

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  ! Mesh spacing in that level
  dx=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim

#if NDIM==3
  ! Gather star particles only.

  ! Loop over grids
!$omp parallel do private(i,igrid,npart1,npart2, str_d, tot_m,ave_u, ave_v, ave_w,&
!$omp                   sig_u,sig_v,sig_w,ipart,jpart,next_part,ind,ind_cell)
  do i=1,active(ilevel)%ngrid
     igrid=active(ilevel)%igrid(i)
     ! Number of particles in the grid
     npart1=numbp(igrid)
     npart2=0

     ! Reset velocity moments
     str_d=0.0
     tot_m=0.0
     ave_u=0.0
     ave_v=0.0
     ave_w=0.0
     sig_u=0.0
     sig_v=0.0
     sig_w=0.0

     ! Count star particles
     if(npart1>0)then
   ipart=headp(igrid)
   ! Loop over particles
   do jpart=1,npart1
      ! Save next particle     <--- Very important !!!
      next_part=nextp(ipart)
      if(ptypep(ipart)==PTYPE_STAR)then
         npart2=npart2+1
         tot_m=tot_m+mp(ipart)
         ave_u=ave_u+mp(ipart)*vp(ipart,1)
         ave_v=ave_v+mp(ipart)*vp(ipart,2)
         ave_w=ave_w+mp(ipart)*vp(ipart,3)
         sig_u=sig_u+mp(ipart)*vp(ipart,1)**2
         sig_v=sig_v+mp(ipart)*vp(ipart,2)**2
         sig_w=sig_w+mp(ipart)*vp(ipart,3)**2
      endif
      ipart=next_part  ! Go to next particle
   end do
     endif

     ! Normalize velocity moments
     if(npart2.gt.0)then
       ave_u=ave_u/tot_m
       ave_v=ave_v/tot_m
       ave_w=ave_w/tot_m
       sig_u=sqrt(sig_u/tot_m-ave_u**2)*scale_v/1d5
       sig_v=sqrt(sig_v/tot_m-ave_v**2)*scale_v/1d5
       sig_w=sqrt(sig_w/tot_m-ave_w**2)*scale_v/1d5
       str_d=tot_m/(2**ndim*vol_loc)*scale_nH
     endif

     ! Loop over cells
     do ind=1,twotondim
       ind_cell=ICELL_OF(igrid,ind)
       ! AGN formation sites
       ! if n_star>0.1 H/cc and v_disp>75 km/s
       if(str_d>0.1.and.MAX(sig_u,sig_v,sig_w)>20.)then
          flag2(ind_cell)=0
       else
          flag2(ind_cell)=1
       end if
     end do
  end do
!$omp end parallel do
  ! End loop over grids

#endif

111 format('  +Entering kjhan_quenching for level ',I2)

end subroutine kjhan_quenching


program axis
 use amr_commons
 use pm_commons
 implicit none
 integer,parameter::n=100000
 real(dp),parameter::major(8)=[19,21,21,24,24,24,12,21],trans(8)=[19,21,0,0,12,16,22,12]
 real(dp)::z,phi,r,b(3,3),diag(3),theory(3),s(3),pi,threshold,f,exact
 integer::j,k,l,num,ax,corner,allowed
 pi=acos(-1.d0)
 mp=1.d0/6
 print '(a)',"axial transverse axis diagonal count total fraction"
 do j=1,size(major)
    num=0
    s=[major(j),trans(j),trans(j)]
    do k=-1,n
       if(k==-1)then
          z=1;phi=0
       else if(k==0)then
          z=1/sqrt(3.d0);phi=pi/4
       else
          z=(2.d0*k-1)/n-1
          phi=pi*(3-sqrt(5.d0))*k
       endif
       r=sqrt(1-z*z)
       b(:,1)=[r*cos(phi),r*sin(phi),z]
       b(:,2)=[z*cos(phi),z*sin(phi),-r]
       b(:,3)=[-sin(phi),cos(phi),0.d0]
       do l=1,3
          vp(2*l-1,:)=sqrt(3.d0)*s(l)*b(:,l)
          vp(2*l,:)=-vp(2*l-1,:)
       end do
       diag=sum(vp**2,dim=1)/6
       theory=s(2)**2+(s(1)**2-s(2)**2)*b(:,1)**2
       if(maxval(abs(diag-theory))>1d-10.or.abs(sum(diag)-sum(s*s))>1d-10)error stop 1
       flag2=-1
       call kjhan_quenching(1)
       allowed=merge(1,0,maxval(theory)>400.d0)
       if(any(flag2/=1-allowed))error stop 2
       if(k==-1)ax=allowed
       if(k==0)corner=allowed
       if(k>0)num=num+allowed
    enddo
    f=dble(num)/n
    if(s(1)>20.and.s(2)<20)then
       threshold=sqrt((400-s(2)**2)/(s(1)**2-s(2)**2))
       if(threshold>=sqrt(.5d0))then
          exact=3*(1-threshold)
          if(abs(f-exact)>.001d0)error stop 3
       endif
    endif
    print '(2i6,2i4,2i9,f12.6)',nint(s(1)),nint(s(2)),ax,corner,num,n,f
 enddo
end program
