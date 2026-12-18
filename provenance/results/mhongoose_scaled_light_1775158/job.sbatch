#!/bin/bash
#SBATCH --job-name=rar-mh-light
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_scaled_light_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_scaled_light_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=$1
script=provenance/tools/mhongoose_scaled_light.sbatch
inputs=provenance/results/mhongoose_dr3_screen_inputs
cmp "$0" <(git -C "$repo" show "$rev:$script")
out=$base/analysis/mhongoose_scaled_light_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
reference=provenance/results/mhongoose_scaled_1775143
git -C "$repo" archive "$rev" provenance/tools "$inputs" "$reference" | tar xf -
data=$project/data/mhongoose
(cd "$reference"; sha256sum --strict --status -c artifacts.sha256)
(cd "$data/dr3_eso362";sha256sum --strict --status -c "$out/$reference/eso362.sha256")
cmp "$reference/eso362.csv" "$data/dr3_eso362/photometry.csv"
(cd "$data/dr3_s4g";sha256sum --strict --status -c "$out/$inputs/s4g.sha256")
sha256sum job.sbatch revision.txt "$inputs/"*.csv "$reference/"{artifacts.sha256,eso362.csv,eso362.sha256} "$inputs/s4g.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/mhongoose_scaled_light.py "$data" "$inputs" "$reference" > light.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 light.json > artifacts.sha256
echo MHONGOOSE_SCALED_LIGHT_VERIFIED > COMPLETE
