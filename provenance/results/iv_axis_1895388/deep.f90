! Sparse periodic octree with the prescribed DDO 154 disc and idealized companions in a non-expanding box.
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
 integer,parameter::cap=750000
 real(dp),parameter::pi=acos(-1d0)
 character(16)::arg
 character(12),parameter::label(7)=[character(12)::'u0','u45','u90','t0','t45','t90','t225']
 real(dp)::box,dist,sigma,mass,width,u(3),field,center(3),offset(3),edge
 integer::s,icase,central
 real(dp),allocatable::disc(:),plus(:),minus(:)
 integer::lev,g,c,cell,grid,ng,d,ierr,it(2),i,n,ix,iy
 real(dp)::pos(3),dx,p,a0,ext(3),res(2),balance,hs,hg,ms,mg,ml,vs,vg
 real(dp)::masses(2),contrib(2),halfwidth(3)
 real(dp),allocatable::stars(:,:),gas(:,:)
 real(dp),allocatable::rho(:),pn(:),pq(:),ph(:),grad(:,:,:)
call mpi_init(ierr)
 call get_command_argument(1,arg)
 read(arg,*)nlevelmax
 if(nlevelmax<10.or.nlevelmax>13)error stop 1
 ncpu=1;ncoarse=1;amr_block_size=8;boxlen=1d0;levelmin=4
 call get_command_argument(2,arg)
 read(arg,*)box
 call get_command_argument(3,arg)
 read(arg,*)edge
 ml=.5d0
 if((box/=256d0.and.box/=512d0).or.edge<8.5d0.or.edge>12d0)error stop 1
 dist=32d0/box
 sigma=3.2d0/box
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
    halfwidth=[edge,edge,.75d0]/box
    if(dx*box>=.5d0)halfwidth=[edge+1d0,edge+1d0,2d0]/box
    do g=1,active(lev)%ngrid
       grid=active(lev)%igrid(g)
       do c=1,8
          do d=1,3
             pos(d)=xg(grid,d)+(ibits(c-1,d-1,1)-0.5d0)*dx
          enddo
          if(lev>=levelmin.and.any(abs(pos-.5d0)>halfwidth+2*dx))then
             ! Use the same symmetric mesh even when the companion is absent.
             offset=abs(pos-.5d0)-[dist,0d0,0d0]
             if(dx*box<=1d0.or.maxval(abs(offset))>3*sigma+2*dx)cycle
          endif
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
 print *, 'FINE_EDGE_KPC',box*maxval(abs(m%center(1,:)-.5d0)+m%width/2,mask=m%level==nlevelmax)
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
 allocate(disc(m%n),plus(m%n),minus(m%n))
 disc=rho
 ! Set GM / distance**2 to 0.003 a0 in the isolated point-mass limit.
 mass=0.003d0*a0_mond*units_time**2/units_length*dist**2
 width=sqrt(2d0)*sigma
 do i=1,m%n
    pos=m%center(:,i)-.5d0
    dx=.5d0*m%width(i)
    do s=-1,1,2
       offset=pos-[s*dist,0d0,0d0]
       u=.5d0*(erf((offset+dx)/width)-erf((offset-dx)/width))
       if(s==1)plus(i)=mass*product(u)/m%volume(i)
       if(s==-1)minus(i)=mass*product(u)/m%volume(i)
    enddo
 enddo
 if(maxval(abs([sum(plus*m%volume),sum(minus*m%volume)]/mass-1d0))>1d-10)error stop 10
 print *, 'COMPANION',mass,dist,sigma
 ! Use the central Newtonian acceleration measured for the original single neighbour.
 open(12,file='external.txt',status='old')
 read(12,*)field
 close(12)
 if(abs(field/.003d0-1)>0.1d0.or..not.ieee_is_finite(field))error stop 12
 field=field*a0_mond
 open(10,file='checks.txt',status='new')
 do icase=1,size(label)
    rho=disc
    if(icase>=4)rho=rho+.5d0*(plus+minus)
    select case(icase)
    case(1,4)
       g_ext_mond=[field,0d0,0d0]
    case(2,5,7)
       g_ext_mond=[field,field,0d0]/sqrt(2d0)
       if(icase==7)g_ext_mond=-g_ext_mond
    case(3,6)
       g_ext_mond=[0d0,field,0d0]
    end select
    if(any(rho<0))error stop 11
    pn=0;pq=0
    call qumond_fixed_epoch_fields(m,rho,pn,pq,.false.,ph,p,a0,ext,it,res,balance)
    if(abs(p/(4*pi)-1)>1d-13.or.abs(a0*units_length/units_time**2/a0_mond-1)>1d-13)error stop 5
    if(.not.all(ieee_is_finite([res,balance,p,a0])))error stop 5
    print *, 'SOLVE',trim(label(icase)),it,res,balance
    if(any(res>1d-9).or.balance>1d-12)error stop 5
    if(any(abs(ext*units_length/units_time**2-g_ext_mond)>1d-22))error stop 5
    call composite_slopes(m,pn,grad(:,:,1),ierr)
    if(ierr/=0)error stop 6
    call composite_slopes(m,pq,grad(:,:,2),ierr)
    if(ierr/=0.or..not.all(ieee_is_finite(grad)))error stop 7
    center=0;central=0
    open(11,file=trim(label(icase))//'.bin',access='stream',form='unformatted',status='new')
    do i=1,m%n
       if(m%level(i)/=nlevelmax)cycle
       pos=m%center(:,i)-.5d0
       if(abs(pos(3))>m%width(i))cycle
       if(all(abs(pos)<m%width(i)))then
          central=central+1
          center=center-grad(:,i,1)/8d0
       endif
       write(11)pos,grad(1:2,i,1),grad(1:2,i,2),pn(i),pq(i)
    enddo
    close(11)
    if(central/=8)error stop 8
    if(maxval(abs(center/a0))>1d-8)error stop 13
    write(10,'(A,10(1x,es25.16e3))')trim(label(icase)),res,balance,center/a0,ext/a0,sum(rho*m%volume)
    flush(10)
 enddo
 close(10)
 call mpi_finalize(ierr)
end program
