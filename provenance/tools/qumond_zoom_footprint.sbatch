#!/bin/bash
#SBATCH --job-name=rar-q-zoom-footprint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_zoom_footprint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_zoom_footprint_%j.err

set -euo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?source revision required}
source=provenance/tools/qumond_zoom_footprint.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$source")
initial=$base/runs/qumond_mpi_stellar_1763434
mass=$base/runs/rar_hilbert_restore_1763618
tracer=$base/runs/rar_hilbert_restore_1763964
for parent in "$mass" "$tracer"; do
    (cd "$parent"
     grep -Fxq HILBERT_STREAMING_CHECKPOINT_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
done
cmp "$mass/continuous/effective.nml" "$tracer/continuous/effective.nml"
grep -Fxq RAR_QUMOND_MPI_SINK_VERIFIED "$initial/COMPLETE"
dir=$base/analysis/qumond_zoom_footprint_${SLURM_JOB_ID:?}
mkdir "$dir"
cd "$dir"
git -C "$repo" archive "$revision" "$source" provenance/tools/{qumond_zoom_footprint,lcdm_g205_spatial_refinement_z49}.py | tar xf -
printf '%s\n' "$revision" > revision.txt
cp "$mass/continuous/effective.nml" .
initial_paths=("$initial"/ranks_4/run/composite_epoch_00000_rank*_leaf.tsv)
test "${#initial_paths[@]}" -eq 4
sha256sum "${initial_paths[@]}" "$initial/artifacts.sha256" \
    "$mass/artifacts.sha256" "$tracer/artifacts.sha256" > parents.sha256
for step in 00001 00002; do
    srun --ntasks=1 env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -B \
        provenance/tools/qumond_zoom_footprint.py --initial "${initial_paths[@]}" \
        --mass-cut "$mass/continuous/output_$step/data_$step.h5" \
        --tracer "$tracer/continuous/output_$step/data_$step.h5" > "footprint_$step.tsv"
done
sha256sum provenance/tools/* parents.sha256 revision.txt effective.nml footprint_*.tsv > artifacts.sha256
printf '%s\n' "$SLURM_JOB_ID" > COMPLETE
