#!/bin/bash
#SBATCH --job-name=rar-eso-frames
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/eso_pair_frames_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/eso_pair_frames_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/eso_pair_frames.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/eso_pair_frames_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/eso_pair_{ml_1751907,fine_1751940} | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
for d in provenance/results/eso_pair_{ml_1751907,fine_1751940}; do
    (cd "$d"; sha256sum -c --status artifacts.sha256)
done
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/eso_pair_frames.py

sha256sum revision.txt output_policy.txt job.sbatch products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo ESO_PAIR_FRAMES_COMPLETE > COMPLETE
