#!/bin/bash
#SBATCH --job-name=rar-g434-density-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_matched_density_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_matched_density_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the full analysis revision}
job=${2:?Pass the standard-model snapshot job}
[[ $job =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_matched_density.sbatch")
lcdm=$base/runs/lcdm_g434_qumond_epoch_$job
qumond=$base/runs/qumond_g434_sources_1764313
initial_lcdm=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_deltab
initial_qumond=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_deltab
(
    cd "$lcdm"
    grep -Fxq G434_LCDM_MATCHED_SCALE_FACTOR_VERIFIED COMPLETE
    sha256sum --strict --status -c artifacts.sha256
)
(
    cd "$qumond"
    grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
    printf '%s  %s\n' b4e3ee7f6d145bdedc6227e1e43e4d2e531a92badb9a2eeb8a323f35bd323e70 \
        output_00002/data_00002.h5 | sha256sum --strict --status -c
)
out=$base/analysis/g434_matched_density_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
printf '%s  %s\n' \
    bbc971ff5e63c5dfc5ea8b7e6f89a1f89024adb081dc0a8c4616342c9fe6f9d0 "$initial_lcdm" \
    5f4a3205d219f8a0ba9fe1f2b7a25a6bef9af269d46747d66f706753d3a13ec5 "$initial_qumond" > inputs.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum "$lcdm/artifacts.sha256" "$qumond/checkpoint.sha256" job.sbatch revision.txt \
    provenance/tools/g434_matched_density.py >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE \
    /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_matched_density.py \
    "$initial_lcdm" "$initial_qumond" "$lcdm/zoom/output_00001/data_00001.h5" \
    "$qumond/output_00002/data_00002.h5" density.json
sha256sum --strict --status -c inputs.sha256
sha256sum density.json inputs.sha256 > artifacts.sha256
printf '%s\n' G434_GAS_DENSITY_PAIR_VERIFIED > COMPLETE
