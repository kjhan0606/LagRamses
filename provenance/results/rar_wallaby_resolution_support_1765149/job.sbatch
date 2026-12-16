#!/bin/bash
#SBATCH --job-name=rar-wallaby-hi-support
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_wallaby_hi_support_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_wallaby_hi_support_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_wallaby_resolution_support.sbatch")
out=$base/analysis/rar_wallaby_resolution_support_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
screen=provenance/results/rar_wallaby_dr2_screen_1765059/screen.csv
high=provenance/results/wallaby_dr2_mom0_inputs/files.csv
low=provenance/results/wallaby_dr2_standard_mom0_inputs/files.csv
git -C "$repo" archive "$rev" provenance/tools/rar_wallaby_{dr2_screen,mom0_geometry,resolution_support}.py \
    "$screen" "$high" "$low" | tar xf -
s4g=$project/data/mhongoose/w1_screen/s4g.csv
printf '%s  %s\n' 335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357 "$s4g" |
    sha256sum --status -c -
sha256sum "$s4g" "$screen" "$high" "$low" provenance/tools/*.py job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_wallaby_resolution_support.py \
    "$screen" "$high" "$low" "$project/data/wallaby/dr2_mom0" "$project/data/wallaby/dr2_standard_mom0" "$s4g"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 spatial_recovery.csv > artifacts.sha256
printf '%s\n' WALLABY_RESOLUTION_SUPPORT_COMPLETE > COMPLETE
