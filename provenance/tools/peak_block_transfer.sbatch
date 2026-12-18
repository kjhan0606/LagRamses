#!/bin/bash
#SBATCH --job-name=rar-block-tf
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_block_transfer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_block_transfer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_block_transfer.sbatch")
out=$base/analysis/peak_block_transfer_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
ln -s "$base/initial_conditions/peak_pilot_l14_1775743" zoom
(cd zoom;grep -qx PAIRED_L14_MEASURED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
ln -s "$base/initial_conditions/peak_parent_music_1772889" music
(cd music;grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
git -C "$repo" archive "$rev" provenance/tools/{peak_block_transfer,peak_parent_volume,ramses_snapshot_units,lcdm_g434_music_replay,qumond_parent_spectra}.py | tar xf -
parent=$base/analysis/peak_seed_blocks_1779646
(cd "$parent";grep -Fxq SEED_BLOCKS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$parent/summary.json" blocks.json
sha256sum revision.txt job.sbatch provenance/tools/*.py zoom/{q,l}/{work/music.conf,transfer_z99.dat} music/normalization.json music/{q,l}/transfer_z99.dat > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_block_transfer.py > summary.json
sha256sum -c --strict --status inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 blocks.json summary.json > artifacts.sha256
echo BLOCK_TRANSFER_VERIFIED > COMPLETE
