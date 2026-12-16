#!/bin/bash
#SBATCH --job-name=rar-fdm-hjm-sources
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_force_sources_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_force_sources_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the measurement revision}
tool=provenance/tools/fdm_hjm_force_sources
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
low=$base/runs/fdm_hjm_force_1766409_1
high=$base/runs/fdm_hjm_force_1766416_2
uniform=$base/runs/fdm_uniform_projection_1766280
baseline=$base/analysis/fdm_hjm_force_measure_1766417
for run in "$low" "$high" "$uniform" "$baseline"; do
    (cd "$run"; sha256sum --strict --status -c artifacts.sha256)
done
grep -Fxq FDM_HJM_FORCE_MEASURED "$baseline/COMPLETE"
root=$base/analysis/fdm_hjm_force_sources_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Read-only analysis of existing force evolution. No simulations, snapshots, or backups.' > output_policy.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_hjm_force_sources,fdm_amr_boundary_sources,fdm_composite_residual_sources,fdm_amr_interface,fdm_amr_seed_phase_control,fdm_amr_seed_phase,fdm_amr_composite_native,fdm_timestep_convergence,fdm_uniform_projection,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/*.py tests/*.py "$low/artifacts.sha256" \
    "$high/artifacts.sha256" "$uniform/artifacts.sha256" "$baseline/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$root/tests
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" \
    "$low" "$high" "$uniform/mesh256" "$baseline" > sources.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.json > artifacts.sha256
printf '%s\n' FDM_HJM_FORCE_SOURCES_MEASURED > COMPLETE
