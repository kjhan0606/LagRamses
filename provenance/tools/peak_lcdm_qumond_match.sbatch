#!/bin/bash
#SBATCH --job-name=rar-lq-match
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_qumond_match_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_qumond_match_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
lid=${2:?Lambda-CDM fixed-pc job}
[[ $lid =~ ^[0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_lcdm_qumond_match.sbatch")
out=$base/analysis/peak_lcdm_qumond_match_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_lcdm_qumond_match.py" > compare.py
ln -s "$base/analysis/peak_fixed_pc_$lid" l
ln -s "$base/analysis/peak_fixed_pc_1778797" q
for d in l q; do
    (cd "$d"; grep -Fxq FIXED_PC_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
done
sha256sum job.sbatch revision.txt compare.py l/{artifacts.sha256,summary.json,vectors.npz} q/{artifacts.sha256,summary.json,vectors.npz} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -IsB compare.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt summary.json > artifacts.sha256
echo LCDM_QUMOND_EARLY_MATCH_VERIFIED > COMPLETE
