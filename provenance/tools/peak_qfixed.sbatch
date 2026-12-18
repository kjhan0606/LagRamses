#!/bin/bash
#SBATCH --job-name=rar-qfixed-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qfixed_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qfixed_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/builds
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_qfixed.sbatch")
stage=$base/peak_eint_stage_1779989
flux=$base/peak_limited_1780300
for d in "$stage" "$flux"; do (cd "$d";sha256sum --strict --status -c artifacts.sha256);done
out=$base/peak_qfixed_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
cp -r "$stage/patch" .
cp "$flux"/{caller.o,kernel.f90} .
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$flux/compiler.txt"
/home/kjhan/miniconda3/bin/python3 -IsB - "$stage" "$flux" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex
import subprocess
import sys

stage, flux = map(Path, sys.argv[1:])
commands = (flux/"build.log").read_text().splitlines()
link = shlex.split(commands[-1])
link[link.index(str(stage/"instrumented.o"))] = "instrumented.o"
s = (stage/"instrumented.f90").read_text()
w = (flux/"wrapper.f90").read_text()
assert s.count("nlevelmax/=8") == w.count("nlevelmax/=8") == 1
# The composite solver requires level 9 to exist. It must have zero octs globally.
w = w.replace("nlevelmax/=8", "nlevelmax/=9")
s = s.replace("nlevelmax/=8", "nlevelmax/=9")
for token, insertion in [
    ("call peak_eint_stage(ilevel,0)", """if(ilevel/=8.or.nlevelmax/=9.or..not.qh_evolve)error stop 'wrong Q mesh'
     if(numbtot(1,9)/=0)error stop 'refinement in fixed mesh test'
     call peak_eint_stage(ilevel,0)"""),
    ("call qumond_evolution_end()", """call qumond_evolution_end()
  if(qh_evolve.and.ilevel==levelmin)call peak_eint_stage(ilevel,6)"""),
    ("state=uold(c,1:5)", """state=uold(c,1:5)
           if(any(uold(c,6:18)<0d0).or..not.all(ieee_is_finite(uold(c,6:18))))error stop 'bad passive'"""),
    ("n=0; bad=0; low=huge(1d0)", """n=0; bad=0; low=huge(1d0)"""),
]:
    assert s.count(token) == 1
    s = s.replace(token, insertion)
# Sum the actual conserved fields around transport and the old half kick.
s = s.replace("real(dp)::state(5),e,low", "real(dp)::totals(5),state(5),e,low")
s = s.replace("n=0; bad=0; low=", "totals=0d0; n=0; bad=0; low=")
s = s.replace("n=n+1\n        if(e<low)", "totals=totals+state\n        n=n+1\n        if(e<low)")
assert s.count("totals=totals+state") == 1
s = s.replace("end subroutine peak_eint_stage", """  write(*,'(A,3(1X,I0),5(1X,ES25.16E3))') 'PEAK_TOTAL',myid,nstep_coarse,stage,totals
end subroutine peak_eint_stage""")
Path("wrapper.f90").write_text(w)
Path("instrumented.f90").write_text(s)
for cmd in [shlex.split(commands[0]), shlex.split(commands[1]),
            shlex.split((stage/"build.log").read_text().splitlines()[0]), link]:
    print(shlex.join(cmd), flush=True)
    subprocess.run(cmd, check=True)
PY
cmp kernel.o "$flux/kernel.o"
sha256sum job.sbatch revision.txt build.log compiler.txt *.f90 *.o patch/lagRamses/* ramses_final3d "$stage/artifacts.sha256" "$flux/artifacts.sha256" > artifacts.sha256
echo Q_FIXED_BUILD_VERIFIED > COMPLETE
