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
 integer,parameter::cap=20000
 real(dp),parameter::sigma=0.5d0**22,pi=acos(-1d0)
 character(8)::arg
 integer::lev,g,j,c,cell,grid,ng,d,ierr,it(2),i,k,n
 real(dp)::pos(3),dx,p,a0,ext(3),res(2),balance,mass,r,t,gn,gq,err(2),den(2),ref(2)
 real(dp),allocatable::rho(:),pn(:),pq(:),ph(:),grad(:,:,:)
call mpi_init(ierr)
 call get_command_argument(1,arg)
 read(arg,*)nlevelmax
 if(nlevelmax<22.or.nlevelmax>24)error stop 1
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
          if(lev>=levelmin.and.maxval(abs(pos-.5d0))>4*sigma+2*dx)cycle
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
 mass=4*pi*5*sigma**2*(a0_mond*3.08d24/(1d12*h0*boxlen_ini))/(1.5d0*omega_m)
 do i=1,m%n
    pos=m%center(:,i)-.5d0
    dx=.5d0*m%width(i)
    rho(i)=mass*product(.5d0*(erf((pos+dx)/(sqrt(2d0)*sigma))-erf((pos-dx)/(sqrt(2d0)*sigma))))/m%volume(i)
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
 ! Isolated spherical reference within three sigma of the box centre.
 err=0;den=0;n=0
 do i=1,m%n
    pos=m%center(:,i)-.5d0
    r=norm2(pos);t=r/sigma
    if(t<1.or.t>=3)cycle
    if(m%level(i)/=nlevelmax)error stop 8
    n=n+1
    gn=p*mass*(erf(t/sqrt(2d0))-sqrt(2/pi)*t*exp(-.5d0*t**2))/(4*pi*r*r)
    gq=.5d0*(1+sqrt(1+4*a0/gn))*gn
    ref=[gn,gq]
    do k=1,2
       err(k)=err(k)+sum((grad(:,i,k)-ref(k)*pos/r)**2)
       den(k)=den(k)+ref(k)**2
    enddo
 enddo
 if(n<1.or.any(den<=0))error stop 9
 print *, 'RMS',nlevelmax,n,sqrt(err/den)
call mpi_finalize(ierr)
end program
