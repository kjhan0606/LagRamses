#!/bin/bash
#SBATCH --job-name=rar-g434-heat-split
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_thermal_split_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_thermal_split_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pinned source revision}
tools=provenance/tools
cmp "$0" <(git -C "$repo" show "$rev:$tools/g434_thermal_split.sbatch")
root=$base/runs/qumond_g434_sources_
mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
for j in 1764616 1765335 1765503; do
    (cd "$root$j"
     if [[ $j == 1765503 ]]; then grep -Fxq G434_NEWTON_GRAVITY_CONTROL_VERIFIED COMPLETE
     else grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE; fi
     sha256sum --strict --status -c checkpoint.sha256)
done
out=$base/analysis/g434_thermal_split_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" -- "$tools"/{g434_thermal_split,g434_timestep_fields,g434_matched_thermal,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" > inputs.sha256
sha256sum revision.txt job.sbatch "$tools/"*.py "${root}"{1764616,1765335,1765503}/checkpoint.sha256 >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tools/g434_thermal_split.py" \
    "${root}1764616/output_00003/data_00003.h5" "${root}1765335/output_00003/data_00003.h5" \
    "${root}1765503/output_00001/data_00001.h5" "$mask" thermal_split.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 thermal_split.json > artifacts.sha256
printf 'G434_MATCHED_THERMAL_SPLIT_COMPLETE\n' > COMPLETE
