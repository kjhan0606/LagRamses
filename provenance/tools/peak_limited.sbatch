#!/bin/bash
#SBATCH --job-name=rar-limited
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_limited_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_limited_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_limited.sbatch")
ref=$base/builds/peak_eint_stage_1779989
(cd "$ref";grep -Fxq EINT_WORK_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
out=$base/builds/peak_limited_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show dc1f2173:patch/cuRamses/umuscl.kjhan.f90 > umuscl.kjhan.f90
cmp umuscl.kjhan.f90 "$base/builds/paired_fft_1760792/source/patch/cuRamses/umuscl.kjhan.f90"
git -C "$repo" show "$rev:provenance/tools/peak_limited.inc" > body.inc
git -C "$repo" show "$rev:provenance/tools/peak_face_kernel.f90" > serial.f90
git -C "$repo" show "$rev:provenance/tools/peak_face_mpi.py" > peak_face_mpi.py
/home/kjhan/miniconda3/bin/python -IsB peak_face_mpi.py serial.f90 kernel.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python3 -B - "$ref" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, sys, subprocess
ref=Path(sys.argv[1])
flags,link=map(shlex.split,(ref/"build.log").read_text().splitlines()[:2])
def run(cmd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
idx,=[i for i,x in enumerate(link) if Path(x).name=="godunov_fine.kjhan.o"]
assert Path(link[idx]).is_absolute() and link.count("instrumented.o")==1
link[link.index("instrumented.o")]=str(ref/"instrumented.o")
src=Path("umuscl.kjhan.f90").read_text()
assert src.count("*dtxhalf")==3
decl=src[src.index("subroutine unsplit("):src.index("#ifndef _OPENMP",src.index("subroutine unsplit("))]
assert decl.count("::gravin")==1
decl=decl.replace("subroutine unsplit(","subroutine peak_unsplit(")
decl=decl.replace("  implicit none","  use amr_commons, only: myid,nstep_coarse,active\n  use peak_face_kernel, only: kick,limit_face\n  implicit none")
Path("wrapper.f90").write_text(decl+Path("body.inc").read_text())
run(["mpiifx","-O2","-fp-model","strict","-c","kernel.f90","-o","kernel.o"])
run(flags[:flags.index("-c")]+["-fp-model","strict","-c","wrapper.f90","-o","wrapper.o"])
run(["objcopy","--redefine-sym","unsplit_=peak_unsplit_",link[idx],"caller.o"])
for name,obj in [("reference",link[idx]),("caller","caller.o")]:
    run(["objcopy","-O","binary","--only-section=.text",obj,name+".text"])
assert Path("caller.text").stat().st_size>0
run(["cmp","reference.text","caller.text"])
assert b" U peak_unsplit_" in subprocess.check_output(["nm","caller.o"])
link[idx:idx+1]=["caller.o","wrapper.o","kernel.o"]
run(link)
PY
sha256sum job.sbatch revision.txt compiler.txt peak_face_mpi.py build.log *.text *.f90 *.o ramses_final3d "$ref/artifacts.sha256" > artifacts.sha256
echo LIMITED_BUILD_VERIFIED > COMPLETE
