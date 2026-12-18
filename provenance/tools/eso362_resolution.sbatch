#!/bin/bash
#SBATCH --job-name=rar-eso362-hi
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/eso362_resolution_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/eso362_resolution_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=$1
script=provenance/tools/eso362_resolution.sbatch
inputs=provenance/results/mhongoose_dr3_screen_inputs
cmp "$0" <(git -C "$repo" show "$rev:$script")
out=$base/analysis/eso362_resolution_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
reference=provenance/results/mhongoose_scaled_1775143
prior=provenance/results/mhongoose_scaled_light_1775158
git -C "$repo" archive "$rev" provenance/tools "$inputs" "$reference" "$prior" | tar xf -
for d in "$prior" "$reference"; do (cd "$d"; sha256sum --strict --status -c artifacts.sha256);done
sha256sum job.sbatch revision.txt "$inputs/"*.csv "$reference/"{artifacts.sha256,eso362.csv} "$prior/"{artifacts.sha256,r00.csv} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/eso362_resolution.py "$project/data/mhongoose" "$inputs" "$reference" "$prior" > support.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 support.json > artifacts.sha256
echo ESO362_RESOLUTION_VERIFIED > COMPLETE
