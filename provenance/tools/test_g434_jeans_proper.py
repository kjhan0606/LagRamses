"""Compile the actual CPU unit conversion, startup and cooling floor statements in isolation."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
COOL = Path("patch/cuRamses/cooling_fine.kjhan.f90")
PATCH = ROOT / "provenance/tools/g434_jeans_proper.patch"

MODULES = """
module amr_commons
 implicit none
 integer,parameter::dp=kind(1.d0)
 integer::nlevelmax=12,icoarse_min=0,icoarse_max=0,myid=2
 logical::cosmo=.true.
 real(dp)::units_density=1,units_length=1,units_time=1,omega_m=.3d0,omega_b=.05d0,h0=70
 real(dp)::boxlen_ini=20,boxlen=1,aexp,twopi=2*acos(-1.d0),dr_proper=0
end module
module hydro_commons
 implicit none
 real(8)::n_star=1,del_star=0,jeans_ncells=4,eeos_poly_coeff,eeos_poly_alpha
 real(8)::T2_star=0,g_star=1.4d0,gamma=5.d0/3
end module
module cooling_module
 implicit none
 real(8)::X=.76d0,mH=1.66d-24,rhoc=1.88d-29,kB=1.38d-16
end module
"""
DRIVER = """
program floor_test
 use amr_commons
 use hydro_commons
 use cooling_module
 implicit none
 real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
 real(dp)::polytropic_constant,dx_phys_cm,nISM,expected,initial,d,proper
 real(dp)::nH(1),T2min(1)
 integer::i,nleaf=1,k
 logical::legacy
 character(10)::version
 call get_command_argument(1,version)
 legacy=version=='legacy'
 do k=0,31
    aexp=merge(0.25d0,0.5d0,btest(k,0))
    X=merge(.5d0,.76d0,btest(k,1))
    d=merge(1.d5,3.d0,btest(k,2))
    icoarse_max=merge(1,0,btest(k,3))
    dr_proper=merge(30.d0,0.d0,btest(k,4))
    call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
    call init_eeos_poly_coeff
    initial=eeos_poly_coeff
    eeos_poly_coeff=-1
    nH(1)=d*scale_nH
    nISM=1
    !INSERT
    if (eeos_poly_alpha/=2.or.initial/=eeos_poly_coeff) error stop 1
    if (abs(T2min(1)/(d*d*initial)-1)>1.d-12) error stop 2
    proper=max(scale_l*boxlen/((icoarse_max+1)*2**nlevelmax),dr_proper*3.085678d21)
    expected=6.67d-8*(d*scale_d*jeans_ncells*proper)**2/(acos(-1.d0)*gamma)
    if(legacy)then
       proper=max(scale_l*boxlen/(aexp*2**nlevelmax),dr_proper*3.085678d21)
       expected=real(6.67e-8,dp)*(d*scale_d*jeans_ncells*proper)**2*scale_nH/acos(-1.d0)
    endif
    if(abs(T2min(1)*(gamma-1)*scale_d*scale_v**2/expected-1)>1.d-12) error stop 3
 enddo
 jeans_ncells=-1
 T2_star=100
 call init_eeos_poly_coeff
 if(eeos_poly_alpha/=g_star.or.abs(eeos_poly_coeff*scale_T2*(gamma-1)/scale_nH**(g_star-1)/100-1)>1.d-12) error stop 4
end program
"""


def source(text):
    init = text.index("subroutine init_eeos_poly_coeff")
    startup = text[init:text.index("end subroutine init_eeos_poly_coeff", init)]+"end subroutine init_eeos_poly_coeff\n"
    start = text.index("  if(jeans_ncells>0)then")
    runtime = text[start:text.index("  ! Loop over cells", start)]
    for marker in ("! Compute temperature from polytrope EOS", "! Compute rho\n", "! Compute polytrope internal energy"):
        start = text.index(marker, start)
        stop = "     endif" if "temperature" in marker else "     end do"
        runtime += text[start:text.index(stop,start)+len(stop)]+"\n"
    units = (ROOT/"patch/cuRamses/units.f90").read_text()
    return MODULES+units+"\n"+startup+DRIVER.replace("!INSERT",runtime)


class ProperJeans(unittest.TestCase):
    def test_build_both(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder/COOL).parent.mkdir(parents=True)
            shutil.copy(ROOT/COOL, folder/COOL)
            for mode in ("legacy", "proper"):
                if mode=="proper":
                    subprocess.run(["git","apply",str(PATCH)],cwd=tmp,check=True)
                (folder/"fixture.f90").write_text(source((folder/COOL).read_text()))
                subprocess.run(["gfortran","-std=f2008","-fcheck=all","-ffpe-trap=invalid,zero,overflow",
                                "fixture.f90","-o","fixture"],cwd=tmp,check=True)
                subprocess.run(["./fixture",mode],cwd=tmp,check=True)
