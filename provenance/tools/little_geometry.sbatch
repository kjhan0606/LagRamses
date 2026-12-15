#!/bin/bash
#SBATCH --job-name=little-geometry
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/little_geometry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/little_geometry_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/little_geometry.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/little_geometry_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'LITTLE THINGS radius columns only. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
summary=provenance/results/rar_feature_sample_20261203/summary.json
git -C "$repo" archive "$rev" provenance/tools/little_geometry.py "$summary" | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
data=/home/kjhan/BackUP/rar/data/littlethings/iorio2017/finalrot.zip
echo "d4c456c65801f65742a6c5b2b377cbd7c05b30db1acca75523554d0b98ce2285  $data" > parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/little_geometry.py "$data" "$summary" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo LITTLE_GEOMETRY_COMPLETE > COMPLETE
