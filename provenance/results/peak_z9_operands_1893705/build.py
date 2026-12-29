"""Instrument only the existing diagnostic minimum. Use the same evolution and link objects."""
import shlex
import subprocess
from pathlib import Path
import sys


def run(args):
    print(shlex.join(args), flush=True)
    subprocess.run(args, check=True)


parent = Path(sys.argv[1])
commands = [shlex.split(row) for row in (parent/"build.log").read_text().splitlines()]
assert len(commands)==5
compile_source, link = commands[2],commands[4]
assert compile_source[0]=="mpiifx" and compile_source[-4:]==["-c","instrumented.f90","-o","instrumented.o"]
assert link[:2]==["mpiifx","-qopenmp"] and link.count("instrumented.o")==1
# Reproduce the binary before introducing any diagnostic statements.
run(link)
run(["cmp","ramses_final3d",str(parent/"ramses_final3d")])
source = (parent/"instrumented.f90").read_text()
start = source.index("subroutine peak_eint_stage(ilevel,stage)")
end = source.index("end subroutine peak_eint_stage", start)
body = source[start:end]


def insert_after(marker, text):
    global body
    assert body.count(marker)==1,marker
    body = body.replace(marker,marker+"\n"+text)


# Track the conserved state from which the minimum was computed in each pass.
# No cursor or additional state is carried from one call to another.
insert_after("  real(16)::wide(5)", "  real(dp)::min_state(5)")
insert_after("           low=e; worst=c", "           min_state=state")
insert_after("  write(*,'(A,3(1X,I0),5(1X,ES25.16E3))') 'PEAK_TOTAL',myid,nstep_coarse,stage,totals",
"""  if(stage==2.or.stage==3)then
     if(worst<=0.or.storage_size(low)/=64)error stop 'invalid minimum trace'
     if(stage==2)then
        write(*,'(A,3(1X,I0),18(1X,ES26.17E3))') 'Z9_PREDICT',myid,nstep_coarse,worst, &
             dtnew(ilevel),f(worst,1:3),uold(worst,1:4),unew(worst,1:5),min_state
     else
        write(*,'(A,3(1X,I0),5(1X,ES26.17E3))') 'Z9_STORED',myid,nstep_coarse,worst,min_state
     endif
  endif""")
Path("instrumented.f90").write_text(source[:start]+body+source[end:])
run(compile_source)
run(link)
