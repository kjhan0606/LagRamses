#!/bin/bash
#SBATCH --job-name=rar-paper3
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_paper3_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_paper3_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper3.sbatch")
out=$base/analysis/rar_paper3_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/rar_paper3.py \
    provenance/results/ngc2403_external_halo_1324385/rings.csv \
    provenance/results/ngc2403_excess_1748438/excess.json |tar xf -
find provenance -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/rar_paper3.py
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch paper3.json > artifacts.sha256
echo PAPER_III_PILOT_CHECKED > COMPLETE
