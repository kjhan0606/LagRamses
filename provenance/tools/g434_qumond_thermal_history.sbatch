#!/bin/bash
#SBATCH --job-name=rar-g434-thermal-history
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_thermal_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_thermal_history_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the full analysis revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_qumond_thermal_history.sbatch")
early=$base/runs/qumond_g434_sources_1764143
late=$base/runs/qumond_g434_sources_1764313
lcdm_mask=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_refmap
qumond_mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
for run in "$early" "$late"; do
    (cd "$run"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE)
done
out=$base/analysis/g434_qumond_thermal_history_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_matched_thermal,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
printf '%s  %s\n' \
    7c6889848c3dce8ed3e2208479015e17644ccf2b23e99d09bdb05a88bafa84d8 "$lcdm_mask" \
    f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$qumond_mask" \
    edcb7985c6e5b975ac4128ec3a2e093d8802d50ddb291fb43f0b36783ac6dab8 "$early/output_00001/data_00001.h5" \
    b4e3ee7f6d145bdedc6227e1e43e4d2e531a92badb9a2eeb8a323f35bd323e70 "$late/output_00002/data_00002.h5" > inputs.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt provenance/tools/*.py \
    "$early/output_00001/info_00001.txt" "$late/output_00002/info_00002.txt" >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE \
    /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_matched_thermal.py \
    "$lcdm_mask" "$qumond_mask" "$early/output_00001/data_00001.h5" \
    "$late/output_00002/data_00002.h5" thermal_history.json --qumond-history
sha256sum --strict --status -c inputs.sha256
sha256sum thermal_history.json inputs.sha256 > artifacts.sha256
printf '%s\n' G434_QUMOND_THERMAL_HISTORY_VERIFIED > COMPLETE
