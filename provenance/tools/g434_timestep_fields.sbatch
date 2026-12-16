#!/bin/bash
#SBATCH --job-name=rar-g434-dt-fields
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_timestep_fields_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_timestep_fields_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
job=$2
[[ "$job" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_timestep_fields.sbatch")
early=$base/runs/qumond_g434_sources_1764616
late=$base/runs/qumond_g434_sources_$job
mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
for root in "$early" "$late"; do
    (cd "$root"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
    sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
done
grep -Fq " $early/artifacts.sha256" "$late/parents.sha256"
out=$base/analysis/g434_timestep_fields_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_timestep_fields,g434_matched_thermal,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar xf -
printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" > inputs.sha256
sha256sum job.sbatch revision.txt provenance/tools/*.py "$early/checkpoint.sha256" \
    "$late/checkpoint.sha256" "$late/comparison.json" >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_timestep_fields.py \
    "$early/output_00003/data_00003.h5" "$late/output_00003/data_00003.h5" "$mask" fields.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 fields.json > artifacts.sha256
printf '%s\n' G434_QUMOND_TIMESTEP_FIELDS_VERIFIED > COMPLETE
