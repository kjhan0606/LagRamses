#!/bin/bash
#SBATCH --job-name=rar-block-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=9G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_block_phases_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_block_phases_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_block_phases_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_block_phases.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
parent=$base/analysis/peak_seed_blocks_1779646
ln -s "$base/initial_conditions/peak_parent_music_1772889" music
(cd music;grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
for d in q l;do ln -s "$(realpath "$parent/$d")" "$d";done
for f in peak_seed_blocks peak_block_phases;do
    git -C "$repo" show "$1:provenance/tools/$f.py" > "$f.py"
done
for pair in peak_pilot_l14_1775743:target peak_seed_blocks_1779646:blocks peak_block_transfer_1779649:transfer;do
    git -C "$repo" show "$1:provenance/results/${pair%:*}/summary.json" > "${pair#*:}.json"
done
git -C "$repo" show "$1:provenance/results/peak_seed_blocks_1779646/inputs.sha256" | grep '  [ql]/ic14/' |sha256sum --strict --status -c -
sha256sum *.py *.json {q,l}/ic14/ic_deltab q/ic14/ic_pvar_00014 music/{q,l}/ics/level_008/ic_deltab > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_block_phases.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo BLOCK_PHASES_VERIFIED > COMPLETE
