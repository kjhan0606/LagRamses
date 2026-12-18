#!/bin/bash
#SBATCH --job-name=rar-p2-dense-summary
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dense_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dense_summary_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
src=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_fit_dense_1778288
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dense_summary_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_paper2_dense_compare.sbatch")
(cd "$src"; grep -Fxq DR1_FIT_DENSE_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/rar_paper2_dense_compare.py" > analysis.py
cp "$src"/{scores.csv,recovery.csv,group_logs.npz} .
sha256sum job.sbatch revision.txt analysis.py scores.csv recovery.csv group_logs.npz > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB analysis.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt analysis.py comparison.json > artifacts.sha256
echo DR1_DENSE_SUMMARY_VERIFIED > COMPLETE
