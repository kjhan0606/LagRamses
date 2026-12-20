"""Rebuild the fixed-mesh diagnostic with independent binary128 rank sums."""
from pathlib import Path
import shlex
import subprocess
import sys

root = Path(sys.argv[1])
cmds = [shlex.split(c) for c in (root/'build.log').read_text().splitlines()]
assert len(cmds)==4 and cmds[2][-3:]==['instrumented.f90','-o','instrumented.o']
assert cmds[-1][0]=='mpiifx' and 'instrumented.o' in cmds[-1]


def run(cmd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)


# Ensure that all the linked objects still match the previous build.
run(cmds[-1])
run(['cmp', 'ramses_final3d', str(root/'ramses_final3d')])
src = (root/'instrumented.f90').read_text()
def extra(line,insert):
    global src
    assert src.count(line)==1,line
    src = src.replace(line,line+'\n'+insert)


extra('  real(dp)::totals(5),state(5),e,low,deficit,h(3)',
      '  real(16)::wide(5)\n  wide=0.0_16')
extra('        totals=totals+state',
      '        if(stage==0.or.stage==3)wide=wide+real(state,16)')
extra(" 'PEAK_TOTAL',myid,nstep_coarse,stage,totals",
      """  if(stage==0.or.stage==3)then
     if(digits(wide(1))<113)error stop 'binary128 required'
     write(*,'(A,3(1X,I0),5(1X,ES45.35E3))') 'WIDE_TOTAL',myid,nstep_coarse,stage,wide
  endif""")
extra('  real(dp)::h(3),impulse(3),work,total(4)',
      '  real(16)::wide(4)\n  wide=0.0_16')
extra('        total(4)=total(4)+work',
      '        wide(1:3)=wide(1:3)+real(impulse,16)\n        wide(4)=wide(4)+real(work,16)')
extra(" 'PEAK_WORK',myid,nstep_coarse,total",
      "  write(*,'(A,2(1X,I0),4(1X,ES45.35E3))') 'WIDE_WORK',myid,nstep_coarse,wide")
Path('instrumented.f90').write_text(src)
run(cmds[2])
run(cmds[3])
