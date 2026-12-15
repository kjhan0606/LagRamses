#!/bin/bash
#SBATCH --job-name=rar-ngc1744-overlap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_overlap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
parent=$base/ngc1744_sky_1751511
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1744_overlap.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/ngc1744_overlap_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Rational replay of projected model tables only. No velocities from observations or snapshots.' "free_bytes=$free" > output_policy.txt
grep -Fxq NGC1744_SKY_COMPLETE "$parent/COMPLETE"
grep -Fxq 5c50e340811cc9a6f196c3ab52d4a3608aebf4fe "$parent/revision.txt"
(cd "$parent"; sha256sum -c --status artifacts.sha256)
sha256sum "$parent/artifacts.sha256" > parents.sha256
git -C "$repo" show "$rev:provenance/tools/ngc1744_overlap.py" > ngc1744_overlap.py
cp "$0" job.sbatch
sha256sum revision.txt job.sbatch output_policy.txt parents.sha256 ngc1744_overlap.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B ngc1744_overlap.py "$parent/products" > overlap.json
sha256sum -c --status inputs.sha256
sha256sum -c --status parents.sha256
sha256sum overlap.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC1744_OVERLAP_COMPLETE > COMPLETE
