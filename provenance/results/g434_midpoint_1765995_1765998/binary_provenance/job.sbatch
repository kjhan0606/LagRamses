#!/bin/bash
#SBATCH --job-name=rar-g434-heat-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_midpoint_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_midpoint_build_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND/builds
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pinned source revision}
tool=provenance/tools/g434_midpoint
cmp "$0" <(git -C "$repo" show "$rev:${tool}_build.sbatch")
ref=$base/qumond_g434_fft_1764118
parent=$base/paired_fft_1760792
(cd "$ref"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 parents.sha256 reference_objects.sha256)
(cd "$parent"; test -s COMPLETE)
out=$base/g434_midpoint_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
p=patch/cuRamses/cooling_fine.kjhan.f90
mkdir -p "${p%/*}"
cp "$parent/source/$p" "$p"
git -C "$repo" show "$rev:${tool}_cooling.patch" > midpoint.patch
patch --batch --forward --fuzz=0 -p1 < midpoint.patch
sha256sum "$ref/artifacts.sha256" "$parent/make.log" "$parent/source/$p" midpoint.patch "$p" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python -sB - "$ref" "$parent" "$p" <<'PY' > build.log 2>&1
from pathlib import Path
import shlex
import subprocess
import sys
ref, parent, source = map(Path, sys.argv[1:])
bin_dir = parent / "source/bin"
def command(log, condition):
    return shlex.split(next(line for line in log.read_text().splitlines()
                           if line.startswith("mpiifx ") and condition(line)))
def run(args):
    print(shlex.join(args), flush=True)
    subprocess.run(args, check=True)
compile_args = command(parent/"make.log", lambda line: line.endswith(" -o cooling_fine.kjhan.o"))
compile_args[compile_args.index("-c")+1] = str(source)
compile_args[compile_args.index("-I../patch/lagRamses")] = "-I"+str(parent/"source/patch/lagRamses")
compile_args.insert(1, "-I"+str(bin_dir))
link = command(ref/"build.log", lambda line: " -o ramses_final3d " in line)
link = [str(ref/arg) if arg.endswith(".o") and not Path(arg).is_absolute() else arg for arg in link]
dest = link.index("-o")+1
link[dest] = "reference-final3d"
run(link)
run(["cmp","reference-final3d",str(ref/"ramses_final3d")])
run(compile_args)
new = ["cooling_fine.kjhan.o" if Path(arg).name=="cooling_fine.kjhan.o" else arg for arg in link]
new[dest] = "ramses_final3d"
if new.count("cooling_fine.kjhan.o") != 1:
    raise ValueError("Expected exactly one replacement object")
run(new)
PY
grep -aFq RAR_COOLING_MIDPOINT_V1 ramses_final3d
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch midpoint.patch "$p" compiler.txt build.log ramses_final3d > artifacts.sha256
printf 'G434_MIDPOINT_COOLING_RELINK_VERIFIED\n' > COMPLETE
