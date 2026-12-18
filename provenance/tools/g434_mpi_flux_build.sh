# Keep the validated IC reader and solver. Backport only the three net flux blocks.
git -C "$repo" show "$rev:patch/lagRamses/amr_step.jaehyun.f90" > current_step.f90
git -C "$repo" show dc1f2173e99278085301d8cc63d55900778cd057:patch/lagRamses/amr_step.jaehyun.f90 > donor_step.f90
cmp donor_step.f90 "$base/runs/rar_hilbert_restore_1763964/patch/lagRamses/amr_step.jaehyun.f90"
/home/kjhan/miniconda3/bin/python -B - "$prior" <<'PY' > build.log 2>&1
from pathlib import Path
import shlex
import subprocess
import sys
prior=Path(sys.argv[1])
current=Path("current_step.f90").read_text()
source=Path("donor_step.f90").read_text()
for tag,anchor,before in (("declarations","  integer::ilevel,icount",False),
                          ("initialization","  if(hydro)call set_unew(ilevel)",False),
                          ("commit","     ! Set uold equal to unew",True)):
    start=current.index("! BEGIN QH net flux "+tag)
    end=current.index("\n",current.index("! END QH net flux "+tag))+1
    block=current[current.rindex("\n",0,start)+1:end]
    assert source.count(anchor+"\n")==1
    pos=source.index(anchor)+(0 if before else len(anchor)+1)
    source=source[:pos]+block+source[pos:]
Path("amr_step.jaehyun.f90").write_text(source)
cmd,link=[shlex.split(x) for x in (prior/"build.log").read_text().splitlines() if x.startswith("mpiifx ")]
obj="amr_step.jaehyun.o"
cmd[cmd.index("-c")+1]="amr_step.jaehyun.f90"
cmd[-1]=obj
link=[obj if Path(a).name==obj else str(prior/a) if a.endswith(".o") else a for a in link]
assert link.count(obj)==1 and str(prior/'qumond_composite_runtime.o') in link
for args in (cmd,link):
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)
PY
