#!/bin/bash
#SBATCH --job-name=rar-ngc2403-z
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_vertical_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_vertical_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full RAR commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc2403_vertical.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/ngc2403_vertical_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf "%s\n" "static analysis only, zero snapshots and backups" "free_bytes=$free" "reserve_bytes=268435456" > output_policy.txt
mkdir revision
git -C "$repo" archive "$revision" \
    provenance/tools/{ngc2403_vertical,ngc2403_lagr_rar,rar_zoom_spherical}.py provenance/results/ngc2403_ml_newton_1284238/comparison.csv | tar -x -C revision
output=vertical.json
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$root/mpl-cache"
srun --ntasks=1 --cpu-bind=cores env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    revision/provenance/tools/ngc2403_vertical.py
sha256sum "$output" revision.txt job.sbatch output_policy.txt > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'NGC2403_VERTICAL_COMPLETE\n' > COMPLETE
