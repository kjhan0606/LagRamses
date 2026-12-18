#!/bin/bash
#SBATCH --job-name=rar-pred-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_predictor_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_predictor_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_predictor.sbatch")
ref=$base/builds/peak_eint_stage_1779808
(cd "$ref";grep -Fxq EINT_STAGE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
out=$base/builds/peak_predictor_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show dc1f2173:patch/cuRamses/umuscl.kjhan.f90 > umuscl.kjhan.f90
cmp umuscl.kjhan.f90 "$base/builds/paired_fft_1760792/source/patch/cuRamses/umuscl.kjhan.f90"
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
idx,=[i for i,x in enumerate(link) if Path(x).name=="umuscl.kjhan.o"]
assert Path(link[idx]).is_absolute() and link.count("instrumented.o")==1
link[link.index("instrumented.o")]=str(ref/"instrumented.o")
src=Path("umuscl.kjhan.f90").read_text()
assert src.count("dtxhalf = dt*half")==1 and src.count("*dtxhalf")==3
compile_cmd=flags[:flags.index("-c")]+["-c","umuscl.kjhan.f90","-o","umuscl.kjhan.o"]
run(compile_cmd)
for name,obj in [("reference",link[idx]),("control","umuscl.kjhan.o")]:
    run(["objcopy","-O","binary","--only-section=.text",obj,name+".text"])
assert Path("control.text").stat().st_size>0
run(["cmp","reference.text","control.text"])
Path("original.f90").write_text(src)
Path("umuscl.kjhan.f90").write_text(src.replace("dtxhalf = dt*half","dtxhalf = 0.0_dp"))
run(compile_cmd)
run(["objcopy","-O","binary","--only-section=.text","umuscl.kjhan.o","modified.text"])
assert Path("modified.text").read_bytes()!=Path("control.text").read_bytes()
link[idx]="umuscl.kjhan.o"
run(link)
PY
sha256sum job.sbatch revision.txt compiler.txt build.log *.text *.f90 *.o ramses_final3d "$ref/artifacts.sha256" > artifacts.sha256
echo PREDICTOR_BUILD_VERIFIED > COMPLETE
