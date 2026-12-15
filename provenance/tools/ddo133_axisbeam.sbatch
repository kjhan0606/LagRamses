#!/bin/bash
#SBATCH --job-name=rar-d13-axisbeam
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_axisbeam_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_axisbeam_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_axisbeam.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_axisbeam_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'H I brightness and synthetic rotation checks only. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_parity_1754407/products/density.csv provenance/results/ddo133_public_inputs provenance/results/ddo133_light_1753075 provenance/results/ddo133_baryons_1674140 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
data=/home/kjhan/BackUP/rar/data/littlethings/ddo133
sed -n "1,2s|  |  $data/|p" provenance/results/ddo133_public_inputs/maps.sha256 >> parents.sha256
sha256sum provenance/results/ddo133_parity_1754407/products/density.csv provenance/results/ddo133_light_1753075/products/geometry.json provenance/results/ddo133_baryons_1674140/ddo133_maps.json >> parents.sha256
prior=$base/ddo133_discaxis_1757363
(cd "$prior"; grep -Fxq DDO133_DISCAXIS_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
sha256sum "$prior/products/rings.csv" >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_axisbeam.py "$data" "$prior/products/rings.csv" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum summary.txt revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_AXISBEAM_COMPLETE > COMPLETE
