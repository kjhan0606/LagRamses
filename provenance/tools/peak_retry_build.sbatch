#!/bin/bash
#SBATCH --job-name=rar-retry-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
runner=provenance/tools/peak_retry_build.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
reference=$base/builds/qumond_g434_fft_1764118
original=$base/builds/paired_fft_1760792/source
restart=$base/runs/rar_hilbert_restore_1763964
parent=$base/runs/peak_parent_qepoch_1772914
(cd "$reference"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 reference_objects.sha256)
cmp "$parent/ramses_final3d" "$reference/ramses_final3d"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
out=$base/builds/peak_retry_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
mkdir -p patch/cuRamses
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 8e0319abfdea32c20414e68d004b35db7141b0ae > donor_source_revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$(cat donor_source_revision.txt):patch/cuRamses/godunov_fine.kjhan.f90" > patch/cuRamses/godunov_fine.kjhan.f90
cmp patch/cuRamses/godunov_fine.kjhan.f90 "$original/patch/cuRamses/godunov_fine.kjhan.f90"
git -C "$repo" show "$rev:provenance/tools/peak_retry.patch" > flux.patch
if [[ ${2:-default} == minmod ]];then
    # Keep the same uniform-grid retry. Both guard and restoration must use minmod.
    test "$(grep -c "slope_type=2" flux.patch)" = 1
    test "$(grep -c "slope_type/=2" flux.patch)" = 1
    sed -i -e "s/slope_type=2/slope_type=1/" -e "s/slope_type\/=2/slope_type\/=1/" flux.patch
else
    [[ ${2:-default} == default ]]
fi
patch --batch --forward --fuzz=0 -p1 < flux.patch
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$reference/compiler.txt"
printf '%s\n' "Single-object diagnostic relink. No simulations or snapshots in build. Free bytes=$free budget=256 MiB." > output_policy.txt
/home/kjhan/miniconda3/bin/python -B - "$reference" "$original" "$restart" <<'PY' > build.log 2>&1
from pathlib import Path
import shlex
import subprocess
import sys

reference, original, restart = map(Path, sys.argv[1:])
source = Path('patch/cuRamses/godunov_fine.kjhan.f90')
compile_line = next(line for line in (original.parent/'make.log').read_text().splitlines()
                    if line.startswith('mpiifx ') and line.endswith(' -o qumond_composite.o'))
compile_args = shlex.split(compile_line)
compile_args[compile_args.index('-I../patch/lagRamses')] = f'-I{original}/patch/lagRamses'
compile_args[1:1] = [f'-I{restart}', f'-I{original}/bin']
compile_args[compile_args.index('-c')+1] = str(source)
compile_args[-1] = 'godunov_fine.kjhan.o'
print(shlex.join(compile_args), flush=True)
subprocess.run(compile_args, check=True)
link_line = next(line for line in (reference/'build.log').read_text().splitlines()
                 if line.startswith('mpiifx ') and ' -o ramses_final3d ' in line)
link = shlex.split(link_line)
for idx, arg in enumerate(link):
    if Path(arg).name == 'godunov_fine.kjhan.o':
        link[idx] = 'godunov_fine.kjhan.o'
    elif arg.endswith('.o') and not Path(arg).is_absolute():
        link[idx] = str(reference/arg)
print(shlex.join(link), flush=True)
subprocess.run(link, check=True)
PY
nm ramses_final3d | grep 'rar_check_transport' > symbols.txt
test -s symbols.txt
sha256sum job.sbatch revision.txt donor_source_revision.txt flux.patch patch/cuRamses/godunov_fine.kjhan.f90 \
    compiler.txt build.log symbols.txt output_policy.txt godunov_fine.kjhan.o ramses_final3d "$reference/artifacts.sha256" > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo RETRY_RELINK_VERIFIED > COMPLETE
