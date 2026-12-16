#!/bin/bash
#SBATCH --job-name=rar-fdm-composite-sources
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_composite_residual_sources_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_composite_residual_sources_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
reference=$2
[[ "$reference" =~ ^[0-9]+$ ]]
uniform=$base/runs/fdm_uniform_projection_$reference
composite=$base/runs/fdm_amr_composite_spatial_1766266
native=$base/runs/fdm_amr_wave_1766056
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_composite_residual_sources.sbatch")
for run in "$uniform" "$composite" "$native"; do
    (cd "$run"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
grep -Fxq FDM_UNIFORM_PROJECTION_MEASURED "$uniform/COMPLETE"
grep -Fxq FDM_AMR_COMPOSITE_SPATIAL_MEASURED "$composite/COMPLETE"
grep -Fxq FDM_AMR_WAVE_CONTROLS_MEASURED "$native/COMPLETE"
out=$base/analysis/fdm_composite_residual_sources_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Read existing density projections and AMR dumps. No new snapshots or backups.' > output_policy.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_composite_residual_sources,fdm_amr_boundary_sources,fdm_uniform_projection,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
sha256sum job.sbatch revision.txt output_policy.txt tests/*.py provenance/tools/*.py \
    "$uniform/artifacts.sha256" "$composite/artifacts.sha256" "$native/artifacts.sha256" > inputs.sha256
export PYTHONPATH=$out/tests OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/fdm_composite_residual_sources.py \
    "$uniform" "$composite/mesh128" "$native/wave128" > sources.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.json > artifacts.sha256
printf 'FDM_COMPOSITE_RESIDUAL_SOURCES_MEASURED\n' > COMPLETE
