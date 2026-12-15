"""Compile unchanged CPU sink selection and gas debit excerpts on a single mock grid."""
from pathlib import Path
import hashlib

src=Path("patch/lagRamses")
s=(src/"sink_particle.kjhan.f90").read_bytes()
assert hashlib.sha256(s).hexdigest()=="790a33781db9f73e46f2602932b497e801e31abe3fac109b39ba2fada86e349e"
lines=s.decode().splitlines()
def excerpt(a,b):
    return "\n".join(lines[a-1:b])+"\n"
assert excerpt(834,842)==excerpt(995,1003)
assert excerpt(876,878)==excerpt(1033,1035)
p=(src/"amr_parameters.jaehyun.f90").read_text()
helpers=p[p.index("  pure logical function rar_birth_allowed"):p.index("  end subroutine rar_seed_densities")+len("  end subroutine rar_seed_densities")]
code="""module amr_parameters
 implicit none
 integer,parameter::dp=kind(1.d0),twotondim=8,amr_block_size=1
 integer::rar_birth_level=1
 logical::qh_fresh_sink=.false.
 real(dp)::rar_birth_cut=.5_dp
contains
"""+helpers+"""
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
 integer::myid=1,nstep_coarse=7
 real(dp)::aexp=.5d0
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
"""+excerpt(6052,6183)+"""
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
"""+excerpt(490,514)+"""
    if(ok(i).neqv.(j==3.or.j>=8))error stop 2
    if(ok(i))then
       e=uold(1,5)
"""+excerpt(834,842)+excerpt(876,878)+"""
       expected=merge(.125d0,.21875d0,j==3)
       debit=(d-uold(1,1))*dx_loc**3
       if(abs(debit-expected)>1d-14.or.abs(debit-msink_new(1))>1d-14)error stop 3
       if(any(abs(uold(1,7:18)/uold(1,1)-before/d)>1d-14))error stop 4
    endif
    print '(i2,2f10.4,i3,l3,3f12.7)',j,disp(j),sum(mp),flag2(1),ok(1),Mseed,msink_new(1),debit
 end do
end program
"""
Path("kernel.F90").write_text(code)
