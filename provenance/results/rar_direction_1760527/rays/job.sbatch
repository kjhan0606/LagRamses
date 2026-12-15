#!/bin/bash
#SBATCH --job-name=rar-raydir
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_raydir_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_raydir_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_raydir.sbatch")
out=$base/analysis/rar_raydir_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/{rar_raydir,rar_direction,ngc2403_lagr_rar,ngc2403_vertical,rar_zoom_spherical}.py \
    provenance/results/ngc2403_vertical_grids_1751178/grids_ml0{5,7}.json |tar xf -
echo "Analysis of existing 512-cubed forces. No simulation or dumps. 128 MiB reserve." > policy.txt
export MPLCONFIGDIR="$out/mpl"
find provenance -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/rar_raydir.py | tee summary.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.txt policy.txt sampled.npz snapshots.json rays.csv > artifacts.sha256
echo RAR_RAY_DIRECTIONS_CHECKED > COMPLETE
