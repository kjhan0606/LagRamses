#!/bin/bash
#SBATCH --job-name=rar-p1-figure-terms
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_shape_terms_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_shape_terms_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
script=provenance/tools/ddo52_shape_terms
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
source=$repo/provenance/results/rar_marginal_1759449/shape
(cd "$source"; sha256sum -c --status inputs.sha256 artifacts.sha256)
out=$base/analysis/ddo52_shape_terms_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:$script.py" > ddo52_shape_terms.py
cp "$source"/{ddo52.csv,report.json} .
sha256sum job.sbatch revision.txt ddo52_shape_terms.py ddo52.csv report.json > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 /home/kjhan/miniconda3/bin/python -sB ddo52_shape_terms.py
cmp polygon.json "$source/polygon.json"
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 ddo52_shape.pdf polygon.json > artifacts.sha256
printf '%s\n' DDO52_SHAPE_TERMS_VERIFIED > COMPLETE
