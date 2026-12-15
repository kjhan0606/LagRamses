#!/bin/bash
#SBATCH --job-name=rar-vorder
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vorder_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vorder_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_vorder.sbatch")
out=$base/analysis/rar_vorder_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/rar_vorder.py \
    provenance/results/rar_direction_1760527/{rays/sampled.npz,direction/directions.csv} |tar xf -
find provenance -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -IB provenance/tools/rar_vorder.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt summary.json pairs.csv selected.csv > artifacts.sha256
echo RAR_VERTICAL_ORDER_CHECKED > COMPLETE
