#!/bin/bash
#SBATCH --job-name=rar-convex-pair
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_convex_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_convex_pair_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_convex_pair.sbatch")
out=$base/analysis/rar_convex_pair_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/rar_convex.py provenance/tools/rar_convex_pair.py \
    provenance/results/ngc2403_external_halo_1324385/rings.csv \
    provenance/results/rar_paper3_1758819/paper3.json \
    provenance/results/ngc2403_table2_1751183/mesh_0.{5,7}.json |tar xf -
find provenance -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/rar_convex_pair.py | tee summary.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.txt bounds.json common.json > artifacts.sha256
echo RAR_CONVEX_PAIR_CHECKED > COMPLETE
