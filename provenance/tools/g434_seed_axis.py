"""Rotate axisymmetric stellar velocity tensors through the production site test."""
from pathlib import Path
from g434_seed_kernel import code

header=code.split("program test")[0]
header=header.replace("numbp(1)=2,headp(1)=1,nextp(2)=[2,0],ptypep(2)=1",
                      "numbp(1)=6,headp(1)=1,nextp(6)=[2,3,4,5,6,0],ptypep(6)=1")
header=header.replace("mp(2),vp(2,3)","mp(6),vp(6,3)")
Path("axis.F90").write_text(header+"""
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
""")
