! Sparse periodic octree with the prescribed NGC 2403 disc in a non-expanding box.
program deep_force
use mpi, only: mpi_init,mpi_finalize
 use amr_commons, only: dp,active,son,xg,ncpu,ncoarse,levelmin,nlevelmax,boxlen, &
      aexp,units_length,units_time,units_density,cosmo,use_mond,a0_mond,g_ext_mond
 use qumond_composite, only: composite_mesh_t,composite_native_build,composite_slopes
 use qumond_composite_runtime, only: qumond_fixed_epoch_fields
 use,intrinsic::ieee_arithmetic,only:ieee_is_finite
#include "amr_index.h"
 implicit none
 type(composite_mesh_t)::m
 integer,parameter::cap=320000
 real(dp),parameter::pi=acos(-1d0)
 character(8)::arg
 integer::lev,g,c,cell,grid,ng,d,ierr,it(2),i,n,ix,iy
 real(dp)::pos(3),dx,p,a0,ext(3),res(2),balance,hs,hg,ms,mg,ml,vs,vg
 real(dp)::masses(2),contrib(2),halfwidth(3)
 real(dp),allocatable::stars(:,:),gas(:,:)
 real(dp),allocatable::rho(:),pn(:),pq(:),ph(:),grad(:,:,:)
call mpi_init(ierr)
 call get_command_argument(1,arg)
 read(arg,*)nlevelmax
 if(nlevelmax<9.or.nlevelmax>11)error stop 1
 ncpu=1;ncoarse=1;amr_block_size=8;boxlen=1d0;levelmin=4
 call get_command_argument(2,arg)
 read(arg,*)ml
 if(ml/=0.5d0.and.ml/=0.7d0)error stop 1
 call get_command_argument(3,arg)
 if(trim(arg)/=''.and.arg/='cross'.and.(nlevelmax/=10.or.(arg/='near'.and.arg/='wide')))error stop 1
 open(12,file='source.txt',status='old')
 read(12,*)units_length,units_time,units_density,hs,hg,ms,mg
 close(12)
 cosmo=.false.;use_mond=.true.;aexp=1d0;a0_mond=1.2d-8;g_ext_mond=0d0
 allocate(active(nlevelmax),xg(cap,3),son(1+8*cap))
 son=0;son(1)=1;xg(1,:)=0.5d0;ng=1
 do lev=1,nlevelmax
    allocate(active(lev)%igrid(cap))
    active(lev)%ngrid=0
 enddo
 active(1)%igrid(1)=1;active(1)%ngrid=1
 do lev=1,nlevelmax-1
    dx=0.5d0**lev
    halfwidth=[3d0,3d0,.375d0]/64
    ! Buffer the coarser surroundings of the three rings.
    if(lev<=7)halfwidth=[7d0,7d0,1d0]/64
    if(lev==8)halfwidth=[4d0,4d0,.625d0]/64
    ! On L10 vary only the x,y boundary. Two parent cells add 0.25 kpc.
    if(lev==9.and.arg=='near')halfwidth(1:2)=2.5d0/64
    if(lev==9.and.arg=='wide')halfwidth(1:2)=3.75d0/64
    ! Put only the last x refinement faces at +/-2 kpc after the two-cell buffer.
    if(lev==nlevelmax-1.and.arg=='cross')halfwidth(1)=2d0/64-2*dx
    do g=1,active(lev)%ngrid
       grid=active(lev)%igrid(g)
       do c=1,8
          do d=1,3
             pos(d)=xg(grid,d)+(ibits(c-1,d-1,1)-0.5d0)*dx
          enddo
          if(lev>=levelmin.and.any(abs(pos-.5d0)>halfwidth+2*dx))cycle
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
 print *, 'FINE_EDGE_KPC',64*maxval(abs(m%center(1,:)-.5d0)+m%width/2,mask=m%level==nlevelmax)
 allocate(rho(m%n),pn(m%n),pq(m%n),ph(m%n),grad(3,m%n,2))
 open(12,file='surface.bin',access='stream',form='unformatted',status='old')
 masses=0;rho=-1
 do lev=levelmin,nlevelmax
    n=2**(lev-1)
    allocate(stars(n,n),gas(n,n))
    read(12)stars,gas
    do i=1,m%n
       if(m%level(i)/=lev)cycle
       pos=abs(m%center(:,i)-.5d0)
       dx=m%width(i)
       ix=int(pos(1)/dx)+1;iy=int(pos(2)/dx)+1
       vs=exp(-(pos(3)-dx/2)/hs)*(1-exp(-dx/hs))/(2*dx)
       vg=exp(-(pos(3)-dx/2)/hg)*(1-exp(-dx/hg))/(2*dx)
       contrib=[stars(ix,iy)*vs*(ml/.5d0),gas(ix,iy)*vg]
       rho(i)=sum(contrib)
       masses=masses+contrib*m%volume(i)
    enddo
    deallocate(stars,gas)
 enddo
 close(12)
 print *, 'MASS',ml,masses
 if(any(rho<0).or..not.all(ieee_is_finite(rho)))error stop 4
 if(any(abs(masses/[ms*(ml/.5d0),mg]-1)>1d-10))error stop 4
 pn=0;pq=0
 call qumond_fixed_epoch_fields(m,rho,pn,pq,.false.,ph,p,a0,ext,it,res,balance)
 print *, 'UNITS',p,a0
 if(abs(p/(4*pi)-1)>1d-13.or.abs(a0*units_length/units_time**2/a0_mond-1)>1d-13)error stop 5
 if(.not.all(ieee_is_finite([res,balance,p,a0])))error stop 5
 print *, 'SOLVE',nlevelmax,it,res,balance
 if(any(res>1d-9).or.balance>1d-12.or.any(ext/=0d0))error stop 5
 call composite_slopes(m,pn,grad(:,:,1),ierr)
 if(ierr/=0)error stop 6
 call composite_slopes(m,pq,grad(:,:,2),ierr)
 if(ierr/=0.or..not.all(ieee_is_finite(grad)))error stop 7
 open(11,file='plane.txt',status='new')
 do i=1,m%n
    pos=m%center(:,i)-.5d0
    if(abs(pos(3))>m%width(i))cycle
    if(arg=='cross')then
       ! Sample both sides of the interface. The reader infers the spacing from z.
       if(maxval(abs(pos(1:2)))>2.95d0/64)cycle
       if(m%level(i)<nlevelmax-1)error stop 8
    else
       if(m%level(i)/=nlevelmax)cycle
    endif
    write(11,'(9(es25.16e3,1x))')pos,grad(1:2,i,1),grad(1:2,i,2),pn(i),pq(i)
 enddo
 close(11)
 call mpi_finalize(ierr)
end program
