"""Isolated CPU parent. Preserve the energy outside bulk motion through a kick."""
from pathlib import Path
import shlex
import subprocess
import sys

src, wide = map(Path,sys.argv[1:])
cmds = [shlex.split(c) for c in (src/'build.log').read_text().splitlines()]
compile_f,link = cmds[2:]
assert compile_f[-3:]==['instrumented.f90','-o','instrumented.o']
obj, = [a for a in link if a.endswith('/synchro_hydro_fine.kjhan.o')]


def run(cmd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)


run(link)
run(['cmp','ramses_final3d',str(wide/'ramses_final3d')])
kernel = Path('original.f90').read_text()
assert kernel.count('subroutine synchydrofine1(')==1
start = kernel.index('  ! Compute internal + magnetic')
mid = kernel.index('  ! Update momentum',start)
end = kernel.index('  ! Update total energy',mid)
tail = kernel.index('end subroutine synchydrofine1',end)
# Evaluate kinetic energy from the actual stored momenta. Round once when
# writing the conserved energy, preserving the original momentum update.
kernel = kernel[:start]+"""  real(16)::thermal(nvector),rho_z9_diag,kenergy
  if(ndim/=3.or.nlevelmax/=9.or.levelmin/=8)error stop 'wrong mesh for parent'
  do i=1,ncell
     rho_z9_diag=real(uold(ind_cell(i),1),16)
     if(rho_z9_diag<=real(smallr,16))error stop 'invalid density for parent kick'
     kenergy=sum(real(uold(ind_cell(i),2:4),16)**2)/(2.0_16*rho_z9_diag)
     thermal(i)=real(uold(ind_cell(i),neul),16)-kenergy
  end do
"""+kernel[mid:end]+"""  do i=1,ncell
     rho_z9_diag=real(uold(ind_cell(i),1),16)
     kenergy=sum(real(uold(ind_cell(i),2:4),16)**2)/(2.0_16*rho_z9_diag)
     uold(ind_cell(i),neul)=real(thermal(i)+kenergy,dp)
     if(abs((real(uold(ind_cell(i),neul),16)-kenergy)-thermal(i)) > &
          0.501_16*real(spacing(uold(ind_cell(i),neul)),16))error stop 'energy rounding'
  end do
"""+kernel[tail:]
Path('sync.f90').write_text(kernel)

# Keep the original binary64 sign check, and evaluate the two recorded
# minima around the endpoint kick with the same high precision as the kick.
s = (wide/'instrumented.f90').read_text()
token = "        if(.not.ieee_is_finite(e))error stop \"nonfinite eint\""
assert s.count(token)==1
s = s.replace(token,token+"""
        if(stage==5.or.stage==6)then
           if(e<=0d0)error stop 'nonpositive binary64 thermal energy'
           e=real(real(state(5),16)-sum(real(state(2:4),16)**2)/(2.0_16*real(state(1),16)),dp)
        endif""")
Path('instrumented.f90').write_text(s)
run(compile_f)
run(compile_f[:-3]+['-fp-model','strict','sync.f90','-o','sync.o'])
link[link.index(obj)] = 'sync.o'
run(link)
