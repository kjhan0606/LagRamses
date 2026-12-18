#!/bin/bash
#SBATCH --job-name=rar-ring-ref
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_reference_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_reference_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ring_reference.sbatch")
out=$base/analysis/peak_ring_reference_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
for p in peak_disc_multipoles peak_ring_reference;do
    git -C "$repo" show "$rev:provenance/tools/$p.py" > "$p.py"
done
git -C "$repo" show "$rev:provenance/results/peak_disc_multipoles_1776173/comparison.tsv" > comparison.tsv
git -C "$repo" show "$rev:provenance/results/peak_disc_force_1775299/curves.tsv" > curves.tsv
sha256sum job.sbatch revision.txt *.py curves.tsv comparison.tsv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mv comparison.tsv previous.tsv
/home/kjhan/miniconda3/bin/python -IsB peak_disc_multipoles.py
cmp comparison.tsv <(git -C "$repo" show "$rev:provenance/results/peak_disc_multipoles_1776173/comparison.tsv")
env -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_ring_reference.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 reference.tsv comparison.tsv shape.tsv > artifacts.sha256
echo RING_REFERENCE_VERIFIED > COMPLETE
