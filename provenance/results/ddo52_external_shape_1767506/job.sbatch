#!/bin/bash
#SBATCH --job-name=rar-ddo52-ext-shape
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_ext_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_ext_shape_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass full source revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_external_shape.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 67108864
root=$base/analysis/ddo52_external_shape_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Reanalyse archived DDO 52 accelerations and already accessed public speeds.' \
    'No simulation, new observed data, snapshots or backups. Output is a small JSON and log.' \
    "free_bytes=$free" > output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/ddo52_external_shape.py \
    provenance/results/ddo52_external_field_1767487/external_field_rings.csv \
    provenance/results/ddo52_box_force_1767465/box_rings.csv \
    provenance/results/ddo52_score_1662465/score.json | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ddo52_external_shape.py > shape.json
sha256sum revision.txt output_policy.txt shape.json provenance/tools/ddo52_external_shape.py \
    provenance/results/ddo52_external_field_1767487/external_field_rings.csv \
    provenance/results/ddo52_box_force_1767465/box_rings.csv \
    provenance/results/ddo52_score_1662465/score.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf '%s\n' DDO52_EXTERNAL_SHAPE_COMPLETE > COMPLETE
