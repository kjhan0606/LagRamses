#!/bin/bash
#SBATCH --job-name=rar-mhongoose-dr3
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_dr3_screen_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_dr3_screen_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=$1
script=provenance/tools/mhongoose_dr3_screen.sbatch
inputs=provenance/results/mhongoose_dr3_screen_inputs
prior=provenance/results/rar_feature_sample_20261203/centres.csv
maps=$project/data/mhongoose/dr3_r05
s4g=$project/data/mhongoose/w1_screen/s4g.csv
cmp "$0" <(git -C "$repo" show "$rev:$script")
out=$base/analysis/mhongoose_dr3_screen_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools "$inputs" "$prior" | tar xf -
sha256sum job.sbatch revision.txt "$inputs/"*.csv "$prior" "$s4g" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/mhongoose_dr3_screen.py \
    "$maps" "$inputs/files.csv" "$inputs/targets.csv" "$prior" "$s4g"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.csv geometry.csv > artifacts.sha256
printf 'MHONGOOSE_DR3_IMAGING_SCREEN_VERIFIED\n' > COMPLETE
