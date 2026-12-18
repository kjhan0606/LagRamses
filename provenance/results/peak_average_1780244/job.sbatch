#!/bin/bash
#SBATCH --job-name=rar-average
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_average_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_average_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_average.sbatch")
ref=$base/builds/peak_eint_stage_1779808
(cd "$ref";grep -Fxq EINT_STAGE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/peak_average_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_average.f90" > average.f90
git -C "$repo" show "$rev:provenance/tools/peak_face_kernel.f90" > kernel.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_STACKSIZE=128M
ulimit -s unlimited
ulimit -c 0
/home/kjhan/miniconda3/bin/python3 -B - "$ref" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, sys, subprocess
ref=Path(sys.argv[1])
flags,link=map(shlex.split,(ref/"build.log").read_text().splitlines()[:2])
def run(cmd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
idx,=[i for i,x in enumerate(link) if Path(x).name=="ramses.o"]
link[link.index("instrumented.o")]=str(ref/"instrumented.o")
run(["objcopy","--redefine-sym","MAIN__=unused_ramses_main",link[idx],"signals.o"])
run(flags[:flags.index("-c")]+["-O2","-fp-model","strict","-c","kernel.f90","-o","kernel.o"])
run(flags[:flags.index("-c")]+["-O0","-check","bounds","-c","average.f90","-o","average.o"])
link[idx:idx+1]=["signals.o","average.o","kernel.o"]
link[link.index("ramses_final3d")]="average"
run(link)
PY
sha256sum average "$ref/artifacts.sha256" > inputs.sha256
./average > average.txt
test "$(wc -l <average.txt)" = 19
sha256sum inputs.sha256 job.sbatch revision.txt kernel.f90 average.f90 average.txt build.log > artifacts.sha256
echo AVERAGE_VERIFIED > COMPLETE
