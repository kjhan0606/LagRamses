#!/bin/bash
#SBATCH --job-name=rar-ddo52-gap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_dense_gap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_dense_gap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ddo52_dense_gap.sbatch")
root=$base/analysis/ddo52_dense_gap_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" archive "$1" 'provenance/tools/*.py' provenance/results/ddo52_stellar_source_20261203/summary.json provenance/results/ddo52_force_grid_1630196/resolution_{rings,gaps}.csv |tar -x
[[ $2 =~ ^[0-9]+$ ]]
src=$base/analysis/ddo52_amr_dense_$2
(cd "$src";grep -Fxq COMPLETE COMPLETE;sha256sum -c --status inputs.sha256;sha256sum -c --status results.sha256)
cp "$src"/extent{128,256,512}.json .
git -C "$repo" show "$1:provenance/results/ddo52_amr_gap_1753760/native.csv" > prior.csv
sha256sum *.json prior.csv provenance/results/*/* revision.txt job.sbatch > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B provenance/tools/ddo52_dense_gap.py > analysis.log
sha256sum -c --status inputs.sha256
sha256sum paired.csv analysis.log inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
