! Static regression on DDO 52 maps. Positions are in unit-box coordinates.
program ddo52_native
 use mpi, only: mpi_init,mpi_finalize
 use amr_commons, only: dp,active,son,xg,ncpu,ncoarse,levelmin,nlevelmax,boxlen
 use qumond_composite
 use,intrinsic::ieee_arithmetic,only:ieee_is_finite
#include "amr_index.h"
 implicit none
 type(composite_mesh_t)::m
 integer::n,cap,i,j,lev,g,c,cell,ng,err,it,field,map
 integer,allocatable::levels(:),row(:),order(:)
 real(dp)::a0,coeff,res,balance
 real(dp),allocatable::xyz(:,:),rho(:,:),rhs(:),p(:),ph(:),grad(:,:),force(:,:)
 call mpi_init(err)
 open(10,file='leaves.bin',form='unformatted',access='stream',status='old')
 read(10)n,nlevelmax,a0,coeff
 if(n<512.or.n>1000000.or.nlevelmax<7.or.nlevelmax>9)error stop 1
 allocate(levels(n),xyz(3,n),rho(n,2))
 read(10)levels,xyz,rho
 close(10)
 ncpu=1;ncoarse=1;amr_block_size=8;boxlen=1d0;levelmin=3
 cap=(n-1)/7+8
 allocate(active(nlevelmax),xg(cap,3),son(1+8*cap),row(1+8*cap))
 row=0;son=0;son(1)=1;xg(1,:)=0.5d0;ng=1
 do lev=1,nlevelmax
    allocate(active(lev)%igrid(cap))
    active(lev)%ngrid=0
 enddo
 active(1)%igrid(1)=1;active(1)%ngrid=1
 do i=1,n
    g=1
    do lev=1,levels(i)
       c=1+sum(merge([1,2,4],0,xyz(:,i)>=xg(g,:)))
       cell=ICELL_OF(g,c)
       if(lev==levels(i))exit
       if(son(cell)==0)then
          ng=ng+1
          if(ng>cap)error stop 2
          son(cell)=ng
          xg(ng,:)=xg(g,:)+sign(0.5d0**(lev+1),xyz(:,i)-xg(g,:))
          active(lev+1)%ngrid=active(lev+1)%ngrid+1
          active(lev+1)%igrid(active(lev+1)%ngrid)=ng
       endif
       g=son(cell)
    enddo
    if(row(cell)/=0)error stop 3
    row(cell)=i
 enddo
 call composite_native_build(m,err)
 if(err/=0.or.m%n/=n)error stop 4
 order=row(m%cell)
 if(any(order==0))error stop 5
 if(any(m%center/=xyz(:,order)).or.any(m%level/=levels(order)))error stop 6
 allocate(rhs(n),p(n),ph(n),grad(3,n),force(3,n))
 open(11,file='forces.bin',form='unformatted',access='stream',status='replace')
 do map=1,2
    p=0
    rhs=coeff*rho(order,map)
    do field=1,2
       rhs=rhs-sum(rhs*m%volume)
       call composite_solve(m,rhs,p,1d-9,1200,40,it,res,err,.true.)
       print *, 'SOLVE',n,map,field,it,res,err
       if(err/=0.or.res>1d-9.or..not.ieee_is_finite(res))error stop 7
       call composite_slopes(m,p,grad,err)
       if(err/=0.or..not.all(ieee_is_finite(grad)))error stop 8
       force(:,order)=-grad
       write(11)force
       if(field==2)cycle
       call composite_phantom(m,p,a0,coeff,[0d0,0d0,0d0],ph,err)
       if(err/=0)error stop 9
       balance=abs(sum(ph*m%volume))/sum(abs(ph)*m%volume)
       print *, 'BALANCE',balance
       if(balance>1d-12.or..not.ieee_is_finite(balance))error stop 10
       rhs=rhs+coeff*ph
    enddo
 enddo
 close(11)
 call mpi_finalize(err)
end program
