! Sparse periodic octree with a resolved central Gaussian at a=1.
program deep_force
use mpi, only: mpi_init,mpi_finalize
 use amr_commons, only: dp,active,son,xg,ncpu,ncoarse,levelmin,nlevelmax,boxlen, &
      aexp,h0,boxlen_ini,omega_m,omega_b,omega_l,cosmo,use_mond,a0_mond,g_ext_mond
 use qumond_composite, only: composite_mesh_t,composite_native_build,composite_slopes
 use qumond_composite_runtime, only: qumond_fixed_epoch_fields
 use,intrinsic::ieee_arithmetic,only:ieee_is_finite
#include "amr_index.h"
 implicit none
 type(composite_mesh_t)::m
 integer,parameter::cap=600000
 real(dp),parameter::sigma=0.5d0**17,pi=acos(-1d0)
 character(8)::arg,mesh,source
 integer::lev,g,j,c,cell,grid,ng,d,ierr,it(2),i,k,n
 real(dp)::pos(3),dx,p,a0,ext(3),res(2),balance,mass,r,t,gn,gq,err(2),den(2),ref(2)
real(dp)::ref3(3)
 real(dp),allocatable::rho(:),pn(:),pq(:),ph(:),grad(:,:,:)
call mpi_init(ierr)
 call get_command_argument(1,arg)
 read(arg,*)nlevelmax
 call get_command_argument(2,mesh)
 call get_command_argument(3,source)
 if(nlevelmax<19.or.nlevelmax>22)error stop 1
 ncpu=1;ncoarse=1;amr_block_size=8;boxlen=1d0;levelmin=4
 omega_m=0.0493017d0;omega_l=1d0-omega_m;omega_b=omega_m;h0=67.36d0;boxlen_ini=100d0
 cosmo=.true.;use_mond=.true.;aexp=1d0;a0_mond=1.2d-8;g_ext_mond=0d0
 allocate(active(nlevelmax),xg(cap,3),son(1+8*cap))
 son=0;son(1)=1;xg(1,:)=0.5d0;ng=1
 do lev=1,nlevelmax
    allocate(active(lev)%igrid(cap))
    active(lev)%ngrid=0
 enddo
 active(1)%igrid(1)=1;active(1)%ngrid=1
 do lev=1,nlevelmax-1
    dx=0.5d0**lev
    do g=1,active(lev)%ngrid
       grid=active(lev)%igrid(g)
       do c=1,8
          do d=1,3
             pos(d)=xg(grid,d)+(ibits(c-1,d-1,1)-0.5d0)*dx
          enddo
          if(lev>=levelmin.and.any(abs(pos-.5d0)>[3d0,3d0,1d0]*sigma+2*dx))cycle
          if(mesh=='edge'.and.lev==nlevelmax-1.and.abs(pos(1)-.5d0)>2*sigma)cycle
          ng=ng+1
          if(ng>cap)error stop 2
          cell=ICELL_OF(grid,c)
          son(cell)=ng;xg(ng,:)=pos
          active(lev+1)%ngrid=active(lev+1)%ngrid+1
          active(lev+1)%igrid(active(lev+1)%ngrid)=ng
       enddo
    enddo
 enddo
 call composite_native_build(m,ierr)
 if(ierr/=0)then
    print *, "GEOMETRY_FAILURE",nlevelmax,ierr
    error stop 3
 endif
 if(maxval(m%level)/=nlevelmax)error stop 3
 print *, 'MESH',nlevelmax,m%n,count(m%level==nlevelmax)
 allocate(rho(m%n),pn(m%n),pq(m%n),ph(m%n),grad(3,m%n,2))
 mass=9.27517d9/(2.77536627d11*.6736d0**2*omega_b*(100d0/.6736d0)**3)
 do i=1,m%n
    pos=m%center(:,i)-.5d0
    dx=.5d0*m%width(i)
    ref3=sqrt(2d0)*sigma*[1d0,1d0,.25d0]
    rho(i)=mass*product(.5d0*(erf((pos+dx)/ref3)-erf((pos-dx)/ref3)))/m%volume(i)
    if(source=='ring')then
    ! Redistribute five percent of the mass into a circular Gaussian tube.
    ! Integrate each spherical kernel over the leaf, including coarse leaves.
    rho(i)=0.95d0*rho(i)
    do j=1,128
       t=2*pi*(j-.5d0)/128
       ref3=pos-(2.18d0*.6736d0/1d5)*[cos(t),sin(t),0d0]
       r=sqrt(2d0)*.19d0*.6736d0/1d5
       if(any(abs(ref3)>dx+7*r))cycle
       rho(i)=rho(i)+.05d0*mass/128*product(.5d0*(erf((ref3+dx)/r)-erf((ref3-dx)/r)))/m%volume(i)
    enddo
    endif
 enddo
 if(abs(sum(rho*m%volume)/mass-1)>1d-10)error stop 4
 rho=1-mass+rho
 pn=0;pq=0
 call qumond_fixed_epoch_fields(m,rho,pn,pq,.false.,ph,p,a0,ext,it,res,balance)
 print *, 'SOLVE',nlevelmax,it,res,balance
 if(any(res>1d-9).or.balance>1d-12.or.any(ext/=0d0))error stop 5
 call composite_slopes(m,pn,grad(:,:,1),ierr)
 if(ierr/=0)error stop 6
 call composite_slopes(m,pq,grad(:,:,2),ierr)
 if(ierr/=0.or..not.all(ieee_is_finite(grad)))error stop 7
 open(11,file='plane'//trim(arg)//'.txt',status='new')
 do i=1,m%n
    pos=m%center(:,i)-.5d0
    if(mesh=='wide'.and.m%level(i)/=nlevelmax)cycle
    if(m%level(i)<nlevelmax-1.or.abs(pos(3))>m%width(i))cycle
    write(11,'(7(es25.16e3,1x))')pos,grad(1:2,i,1),grad(1:2,i,2)
 enddo
 close(11)
 call mpi_finalize(ierr)
end program
