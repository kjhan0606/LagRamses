#!/bin/bash
#SBATCH --job-name=rar-fdm-hjm-measure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_force_measure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_force_measure_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the measurement revision}
array=${2:?Pass the completed array ID}
[[ "$array" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_hjm_force_measure.sbatch")
run=$base/runs/fdm_hjm_force_$array
reference=$base/runs/fdm_uniform_projection_1766280
fine="$run"_2
if [[ $# == 3 ]]; then
    [[ "$3" =~ ^[1-9][0-9]*$ ]]
    fine=$base/runs/fdm_hjm_force_${3}_2
fi
for arm in "${run}_0" "${run}_1" "$fine"; do
    (cd "$arm"; grep -Fxq FDM_HJM_FORCE_EVOLVED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
(cd "$reference"; grep -Fxq FDM_UNIFORM_PROJECTION_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
root=$base/analysis/fdm_hjm_force_measure_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Read-only force analysis from registered HJM-wave density snapshots. No simulation, snapshot, or backup.' > output_policy.txt
git -C "$repo" archive "$rev" tests/{check_fdm_clock,check_fdm_interface_flux}.py \
    provenance/tools/{fdm_hjm_force_convergence,fdm_amr_interface,fdm_amr_seed_phase_control,fdm_amr_seed_phase,fdm_amr_composite_native,fdm_timestep_convergence,fdm_uniform_projection,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
sha256sum job.sbatch revision.txt output_policy.txt tests/*.py provenance/tools/*.py \
    "${run}_"[01]/artifacts.sha256 "$fine/artifacts.sha256" "$reference/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$root/tests
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/fdm_hjm_force_convergence.py \
    measure "$run" "$reference/mesh256" --fine-run "$fine" > force.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 force.json > artifacts.sha256
printf '%s\n' FDM_HJM_FORCE_MEASURED > COMPLETE
