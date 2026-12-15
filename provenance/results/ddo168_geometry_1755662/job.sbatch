#!/bin/bash
#SBATCH --job-name=rar-d168-geom
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_geometry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_geometry_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo168_geometry.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo168_geometry_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/sparc_pair_inputs | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
data=/home/kjhan/BackUP/rar/data/rar_pair_168_300
sed -n "/DDO168/s|  |  $data/|p" provenance/results/sparc_pair_inputs/maps.sha256 > parents.sha256
light=$base/ddo168_light_1755630/products/centres.csv
echo "$(git -C "$repo" show "$rev:provenance/results/ddo168_light_1755630/products/centres.csv" | sha256sum | cut -c1-64)  $light" >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo168_force.py "$data" products "$light" --geometry
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo168_geometry.py products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO168_GEOMETRY_COMPLETE > COMPLETE
