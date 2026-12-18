#!/bin/bash
#SBATCH --job-name=rar-taper-response
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=56G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_taper_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_taper_response_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_taper_response.sbatch")
out=$base/analysis/peak_taper_response_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/peak_parent_music_1772889" music
(cd music;grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
git -C "$repo" archive "$rev" provenance/tools/{peak_local_response,peak_long_response,peak_external_field,lcdm_g434_music_replay,qumond_parent_spectra}.py | tar xf -
prior=$base/analysis/peak_long_response_1774354
(cd "$prior";grep -Fxq LONG_RESPONSE_MEASURED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
ln -s "$prior/forces.npz" .
sharp=$base/analysis/peak_local_response_1774403
(cd "$sharp";grep -Fxq LOCAL_RESPONSE_MEASURED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
ln -s "$sharp/local.npz" sharp.npz
sha256sum revision.txt job.sbatch sharp.npz forces.npz provenance/tools/*.py music/normalization.json music/{q,l}/transfer_z99.dat > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_local_response.py --taper > progress.txt
sha256sum -c --strict --status inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 local.npz progress.txt summary.json > artifacts.sha256
echo TAPER_RESPONSE_MEASURED > COMPLETE
