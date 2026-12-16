#!/bin/bash
#SBATCH --job-name=rar-g434-thermal-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_matched_thermal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_matched_thermal_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the full analysis revision}
job=${2:?Pass the standard-model snapshot job}
[[ $job =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_matched_thermal.sbatch")
lcdm=$base/runs/lcdm_g434_qumond_epoch_$job
qumond=$base/runs/qumond_g434_sources_1764313
initial_lcdm=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_refmap
initial_qumond=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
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
out=$base/analysis/g434_matched_thermal_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
printf '%s  %s\n' \
    7c6889848c3dce8ed3e2208479015e17644ccf2b23e99d09bdb05a88bafa84d8 "$initial_lcdm" \
    f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$initial_qumond" > inputs.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum "$lcdm/artifacts.sha256" "$qumond/checkpoint.sha256" job.sbatch revision.txt \
    provenance/tools/g434_matched_thermal.py >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE \
    /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_matched_thermal.py \
    "$initial_lcdm" "$initial_qumond" "$lcdm/zoom/output_00001/data_00001.h5" \
    "$qumond/output_00002/data_00002.h5" thermal.json
sha256sum --strict --status -c inputs.sha256
sha256sum thermal.json inputs.sha256 > artifacts.sha256
printf '%s\n' G434_GAS_THERMAL_PAIR_VERIFIED > COMPLETE
