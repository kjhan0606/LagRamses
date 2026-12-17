#!/bin/bash
#SBATCH --job-name=rar-q-inventory-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_inventory_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_inventory_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned source revision}
prior=${2:?revision before inventory correction}
runner=provenance/tools/qumond_peak_l13_inventory_build.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
reference=$base/builds/qumond_g434_fft_1764118
restore=$base/runs/rar_hilbert_restore_1763964
objects=$base/builds/paired_fft_1760792/source/bin
mpi=$base/runs/qumond_mpi_stellar_1763434
(cd "$reference"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/builds/qumond_peak_l13_inventory_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$prior" > prior_revision.txt
mkdir -p patch/lagRamses
for name in qumond_composite_runtime.f90 amr_index.h; do cp "$restore/patch/lagRamses/$name" patch/lagRamses/; done
git -C "$repo" show "dc1f2173e99278085301d8cc63d55900778cd057:patch/lagRamses/qumond_composite_runtime.f90" | cmp - patch/lagRamses/qumond_composite_runtime.f90
git -C "$repo" diff "$prior" "$rev" -- patch/lagRamses/qumond_composite_runtime.f90 > correction.patch
test -s correction.patch
patch --batch --forward --fuzz=0 -p1 < correction.patch
printf '%s\n' "AMR inventory correction only; no simulations or snapshots. Free bytes=$free; budget=2 GiB." > output_policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$reference/compiler.txt"
/home/kjhan/miniconda3/bin/python -B - "$reference" "$restore" "$objects" "$mpi" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, subprocess, sys
reference, restore, objects, mpi = map(Path, sys.argv[1:])
commands = (objects.parent.parent / 'make.log').read_text().splitlines()
template = shlex.split(next(line for line in commands if line.startswith('mpiifx ') and ' -c ../patch/lagRamses/poisson_commons.f90 ' in line))
flags = template[:template.index('-c')]
flags[flags.index('-I../patch/lagRamses')] = '-Ipatch/lagRamses'
flags[1:1] = ['-I.', f'-I{restore}', f'-I{mpi}', f'-I{objects}']
unit = 'qumond_composite_runtime.o'
cmd = flags + ['-c', 'patch/lagRamses/qumond_composite_runtime.f90', '-o', unit]
print(shlex.join(cmd), flush=True)
subprocess.run(cmd, check=True)
link = shlex.split(next(line for line in (reference / 'build.log').read_text().splitlines() if line.startswith('mpiifx ') and ' -o ramses_final3d ' in line))
assert sum(Path(arg).name == unit for arg in link) == 1
for i, arg in enumerate(link):
    if Path(arg).name == unit:
        link[i] = unit
    elif arg.endswith('.o') and not Path(arg).is_absolute():
        link[i] = str(reference / arg)
print(shlex.join(link), flush=True)
subprocess.run(link, check=True)
PY
nm ramses_final3d | grep -i regrid_gas_inventory > symbols.txt
sha256sum job.sbatch revision.txt prior_revision.txt correction.patch patch/lagRamses/* compiler.txt build.log output_policy.txt symbols.txt ramses_final3d qumond_composite_runtime.o "$reference/artifacts.sha256" > artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo QUMOND_L13_INVENTORY_RELINK_VERIFIED > COMPLETE
