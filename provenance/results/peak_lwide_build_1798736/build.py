"""Reproduce the limited LCDM executable, then add two wide diagnostic sums."""
import shlex
from pathlib import Path
import subprocess
import sys

old, probes = map(Path, sys.argv[1:])
compile_cmd = shlex.split((probes/"build.log").read_text().splitlines()[0])
link = shlex.split((old/"build.log").read_text().splitlines()[-1])
assert link[0] == compile_cmd[0] == "mpiifx"
assert compile_cmd[-3:] == ["instrumented.f90","-o","instrumented.o"]
assert all(x in link for x in ["caller.o","kernel.o","wrapper.o"])
def run(cmd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
run(link)
run(["cmp","ramses_final3d",str(old/"ramses_final3d")])
link[link.index(str(probes/"instrumented.o"))]="instrumented.o"
text = (probes/"instrumented.f90").read_text()

def add(token, lines):
    global text
    assert text.count(token)==1
    text = text.replace(token,token+"\n"+lines)

add("  real(dp)::state(5),e,low,deficit,h(3)", """  real(16)::wide(5)
  wide=0.0_16""")
add("           state=uold(c,1:5)", "           if(stage==0.or.stage==3)wide=wide+real(state,16)")
add("'PEAK_EINT_STAGE',myid,nstep_coarse,ilevel,stage,n,bad,worst,low,deficit",
    """  if(stage==0.or.stage==3)then
     if(digits(wide(1))<113)error stop 'binary128 required'
     write(*,'(A,3(1X,I0),5(1X,ES45.35E3))') 'WIDE_TOTAL',myid,nstep_coarse,stage,wide
  endif""")
add("  real(dp)::h(3),impulse(3),work,total(4)", """  real(16)::wide(4)
  wide=0.0_16""")
add("        total(4)=total(4)+work", """        wide(1:3)=wide(1:3)+real(impulse,16)
        wide(4)=wide(4)+real(work,16)""")
add("'PEAK_WORK',myid,nstep_coarse,total",
    "  write(*,'(A,2(1X,I0),4(1X,ES45.35E3))') 'WIDE_WORK',myid,nstep_coarse,wide")
Path("instrumented.f90").write_text(text)
run(compile_cmd)
run(link)
