#!/bin/bash
#SBATCH --job-name=ddo133-axisvar
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_axisvar_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_axisvar_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_axisvar.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_axisvar_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'DDO 133 mock harmonics only. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/ddo133_axisvar.py | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
grid=$base/ddo133_axisgrid_1757302
(cd "$grid"; grep -Fxq DDO133_AXISGRID_COMPLETE COMPLETE; grep -Fxq 04fedc02adf5cc4f2faa7675d5e1d30cf0efb293 revision.txt; sha256sum -c --status artifacts.sha256)
sha256sum "$grid/products/held.npz" > parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_axisvar.py "$grid/products/held.npz" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_AXISVAR_COMPLETE > COMPLETE
