#!/bin/bash
#SBATCH --job-name=rar-ring-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_response_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ring_response.sbatch")
out=$base/analysis/peak_ring_response_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/analysis/peak_disc_force_1775299" smooth
ln -s "$base/analysis/peak_ring_force_1776183" ring
(cd smooth; grep -Fxq DISC_FORCE_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
(cd ring;grep -Fxq RING_FORCE_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 planes.sha256)
git -C "$repo" show "$rev:provenance/results/peak_ring_reference_1776186/reference.tsv" > reference.tsv
git -C "$repo" show "$rev:provenance/tools/peak_ring_response.py" > measure.py
sha256sum job.sbatch revision.txt measure.py reference.tsv smooth/curves.tsv {smooth,ring}/{artifacts.sha256,plane*.txt} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB measure.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json response.tsv > artifacts.sha256
echo RING_PAIR_MEASURED > COMPLETE
