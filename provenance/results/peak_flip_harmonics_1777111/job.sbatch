#!/bin/bash
#SBATCH --job-name=rar-harmonics
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_harmonics_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_harmonics_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_flip_harmonics.sbatch")
out=$base/analysis/peak_flip_harmonics_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/peak_parent_music_1772889" music
(cd music;grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
git -C "$repo" archive "$rev" provenance/tools/{peak_flip_harmonics,peak_flip_draws,peak_uniform_force,lcdm_g434_music_replay,qumond_parent_spectra}.py | tar xf -
git -C "$repo" show "$rev:provenance/results/peak_flip_draws_1776153/summary.json" > draws.json
sha256sum draws.json revision.txt job.sbatch provenance/tools/*.py music/normalization.json music/{q,l}/transfer_z99.dat > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_flip_harmonics.py > steps.log
sha256sum -c --strict --status inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 steps.log summary.json > artifacts.sha256
echo FLIP_HARMONICS_VERIFIED > COMPLETE
