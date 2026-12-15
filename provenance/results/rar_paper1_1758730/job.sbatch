#!/bin/bash
#SBATCH --job-name=rar-paper1
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_paper1_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_paper1_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper1.sbatch")
out=$base/analysis/rar_paper1_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/rar_paper1.py \
    provenance/results/{ngc7793_bend_data_1749720,ddo154_force_grid_1749719}/same_halo.csv \
    provenance/results/ddo52_fixed_field_1657967/{frozen_prediction.json,predicted_rings.csv} \
    provenance/results/ddo52_score_1662465/score.json \
    provenance/results/ddo52_hi_refit_1746289/products/comparison.{csv,json} |tar xf -
find provenance -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/rar_paper1.py
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch paper1.json ddo52_ranking.pdf > artifacts.sha256
echo PAPER_I_CHECKED > COMPLETE
