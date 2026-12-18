#!/bin/bash
#SBATCH --job-name=rar-align-xfer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_alignment_transfer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_alignment_transfer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_alignment_transfer.sbatch")
out=$base/analysis/peak_alignment_transfer_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/peak_parent_music_1772889" music
(cd music;grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
git -C "$repo" archive "$rev" provenance/tools/{peak_alignment_transfer,lcdm_g434_music_replay,qumond_parent_spectra}.py | tar xf -
sha256sum revision.txt job.sbatch provenance/tools/*.py music/normalization.json music/{q,l}/transfer_z99.dat > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_alignment_transfer.py > summary.json
sha256sum -c --strict --status inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 summary.json > artifacts.sha256
echo TRANSFER_MOMENTS_MEASURED > COMPLETE
