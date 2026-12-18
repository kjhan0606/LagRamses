#!/bin/bash
#SBATCH --job-name=rar-disc-multi
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_multipoles_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_multipoles_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_disc_multipoles.sbatch")
out=$base/analysis/peak_disc_multipoles_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_disc_multipoles.py" > solve.py
git -C "$repo" show "$rev:provenance/results/peak_disc_force_1775299/curves.tsv" > curves.tsv
sha256sum job.sbatch revision.txt solve.py curves.tsv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB solve.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt curves.tsv comparison.tsv shape.tsv > artifacts.sha256
echo MULTIPOLES_VERIFIED > COMPLETE
