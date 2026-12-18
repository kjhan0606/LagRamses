#!/bin/bash
#SBATCH --job-name=rar-gauss-stab
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gauss_stability_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gauss_stability_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_gauss_stability.sbatch")
src=$base/peak_gauss_sites_$2
(cd "$src";grep -Fxq GAUSS_SITES_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
out=$base/peak_gauss_stability_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$src" > source.txt
git -C "$repo" show "$rev:provenance/tools/peak_gauss_stability.py" > measure.py
ln -s "$src/metrics.npz" .
sha256sum measure.py metrics.npz > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB measure.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt inputs.sha256 measure.py summary.json > artifacts.sha256
echo GAUSS_STABILITY_VERIFIED > COMPLETE
