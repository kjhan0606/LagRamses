#!/bin/bash
#SBATCH --job-name=rar-merged-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_merged_inventory_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_merged_inventory_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_merged_inventory_build.sbatch")
ref=$base/builds/g434_sink_popiii_1772756
(cd "$ref"; grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$base/builds/qumond_g434_fft_1764118"; sha256sum --strict --status -c reference_objects.sha256 artifacts.sha256)
test "$(df -B1 --output=avail "$base" |tail -1)" -gt 2147483648
out=$base/builds/lcdm_merged_inventory_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo 'CPU diagnostic relink only, no snapshots or backups. Budget 2 GiB.' > output_policy.txt
mkdir -p patch/lagRamses
cp "$ref/patch/lagRamses/amr_index.h" patch/lagRamses/
git -C "$repo" show "$rev:patch/cuRamses/diag_eint.f90" > diag_eint.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python3 -B - "$ref" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, sys, subprocess
ref=Path(sys.argv[1])
lines=(ref/"build.log").read_text().splitlines()
flags=shlex.split(next(s for s in lines if " -c patch/lagRamses/sink_particle.kjhan.f90 " in s))
link=shlex.split(next(s for s in lines if " -o ramses_final3d " in s))
index,=[i for i,arg in enumerate(link) if Path(arg).name=="diag_eint.o"]
for i,arg in enumerate(link):
    if arg.endswith(".o") and not Path(arg).is_absolute():
        link[i]=str(ref/arg)
link[index]="diag_eint.o"
for command in (flags[:flags.index("-c")]+["-c","diag_eint.f90","-o","diag_eint.o"],link):
    print(shlex.join(command),flush=True)
    subprocess.run(command,check=True)
PY
grep -aFq RAR_MERGED_AGN_INVENTORY_V1 ramses_final3d
sha256sum job.sbatch revision.txt output_policy.txt compiler.txt build.log diag_eint.f90 diag_eint.o patch/lagRamses/amr_index.h ramses_final3d "$ref/artifacts.sha256" > artifacts.sha256
echo MERGED_INVENTORY_BUILD_VERIFIED > COMPLETE
