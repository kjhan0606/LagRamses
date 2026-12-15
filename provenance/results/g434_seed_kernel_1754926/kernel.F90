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
 integer::numbp(1)=2,headp(1)=1,nextp(2)=[2,0],ptypep(2)=1,PTYPE_STAR=1
 real(dp)::mp(2),vp(2,3)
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

program test
 use amr_commons
 use pm_commons
 implicit none
 integer::ind_cell(1)=1,ind_cell_new(1)=1,i=1,index_sink=1,ilevel=1,ichem=7,nvar=18,j
 logical::star=.true.,ok(1)
 real(dp)::uold(1,18),rho_star(1),d,star_ratio,temp,d_jeans,d_thres,d_star,gamma,smallc
 real(dp)::pi,dx_loc,factG,e,Mseed,scale_m,msink_new(1),before(12),debit,expected
 real(dp),parameter::disp(9)=[19.d0,20.d0,21.d0,21.d0,21.d0,21.d0,21.d0,21.d0,21.d0]
 pi=acos(-1.d0);dx_loc=.5d0;factG=pi/4;gamma=5.d0/3;smallc=1.d-10
 scale_m=2d33
 print '(a)',"case dispersion octet_stars flag accepted cap mass debit"
 do j=1,9
    mp=.5d0
    if(j==4)mp=.045d0
    vp=0;vp(:,2)=[-disp(j),disp(j)]
    if(j==9)vp(:,2)=vp(:,2)+100.d0
    flag2=-1
    call kjhan_quenching(ilevel)
    if(any(flag2/=merge(1,0,j<=2.or.j==4)))error stop 1
    uold=0;uold(1,1)=2;uold(1,5)=1.5d0
    uold(1,7:17)=.02d0;uold(1,18)=1.5d0
    if(j==5)uold(1,18)=1.d0
    d_star=1.d0;rho_star=1.d0
    if(j==6)rho_star=.99d0
    if(j==7)uold(1,5)=4.5d0
    before=uold(1,7:18)
    ok=.true.;msink_new=0;debit=0
    Mseed=merge(.125d0,.25d0,j==3)
          d=uold(ind_cell(i),1)
          star_ratio=rho_star(ind_cell(i))/(d+rho_star(ind_cell(i)))

          ! Jeans length related density threshold
          temp=max(uold(ind_cell(i),5)*(gamma-1.0),smallc**2)
          d_jeans=temp*pi/(4.0d0*dx_loc)**2/factG
          d_thres=d_jeans

          ! User defined density threshold
          !d_thres=dd_sink

           ! Check if the stellar density is higher than a star formation threshold
           if(star.and.rho_star(ind_cell(i))<d_star)ok(i)=.false.
!!$      ! Check if the star ratio is higher than a certain fraction
!!$      if(star.and.star_ratio<star_ratio_floor)ok(i)=.false.
          ! Check if the density is higher than star formation threshold
          if(d      <d_star )ok(i)=.false.
          ! Check if gas is Jeans unstable
          if(d      <d_thres)ok(i)=.false.
          ! Quenching criterion
           if(flag2(ind_cell(i))==1)ok(i)=.false.
           if(rar_birth_level>0)then
              ! Only imetal was divided by density in the conversion above.
              if(.not.rar_birth_allowed(ilevel,uold(ind_cell(i),nvar),d))ok(i)=.false.
           endif

    if(ok(i).neqv.(j==3.or.j>=8))error stop 2
    if(ok(i))then
       e=uold(1,5)
          temp=max(e*(gamma-1.0),smallc**2)
          d_jeans=temp*pi/(4.0d0*dx_loc)**2/factG
          d_thres=d_jeans
          !d_thres=0.25d0*d

          ! User defined density threshold
          !d_thres=dd_sink

          msink_new (index_sink)=min((d-d_thres/4.0)*dx_loc**3,Mseed*2d33/scale_m)
          uold(ind_cell_new(i),1)=d-msink_new(index_sink)/dx_loc**3
          if(rar_birth_level>0)call rar_seed_densities(uold(ind_cell_new(i),ichem:nvar), &
               d,uold(ind_cell_new(i),1))

       expected=merge(.125d0,.21875d0,j==3)
       debit=(d-uold(1,1))*dx_loc**3
       if(abs(debit-expected)>1d-14.or.abs(debit-msink_new(1))>1d-14)error stop 3
       if(any(abs(uold(1,7:18)/uold(1,1)-before/d)>1d-14))error stop 4
    endif
    print '(i2,2f10.4,i3,l3,3f12.7)',j,disp(j),sum(mp),flag2(1),ok(1),Mseed,msink_new(1),debit
 end do
end program
