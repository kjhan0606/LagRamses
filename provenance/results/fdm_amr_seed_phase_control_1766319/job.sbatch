#!/bin/bash
#SBATCH --job-name=rar-fdm-phase-analysis
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_seed_phase_reanalysis_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_seed_phase_reanalysis_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
job=${2:?Pass the simulation job}
[[ "$job" =~ ^[1-9][0-9]*$ ]]
control=$base/runs/fdm_amr_seed_phase_control_$job
baseline=$base/runs/fdm_amr_composite_native_1766242
reference=$base/runs/fdm_amr_uniform_reference_1766179
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_seed_phase_reanalysis.sbatch")
(
    cd "$control"
    sha256sum --strict --status -c inputs.sha256
    grep -Fq 'Run completed' run.log
    grep -Fq 'FFT direct solve DONE' run.log
    grep -Fq 'RAR_FDM_INTERPOLATE_SEED_PHASE_V1 32768' run.log
    if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
    shopt -s nullglob
    snapshots=(output_[0-9]*)
    backups=(backup_[0-9]*)
    test "${#snapshots[@]}" -eq 2
    test "${#backups[@]}" -eq 0
    for id in 00001 00002; do
        test -f "output_$id/COMPLETE"
        test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((160*1024*1024))"
    done
)
for run in "$baseline" "$reference"; do
    (cd "$run"; sha256sum --strict --status -c artifacts.sha256)
done
out=$base/analysis/fdm_amr_seed_phase_reanalysis_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "Postprocess the completed wave evolution from job $job. No simulation, snapshot, or backup." > output_policy.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_seed_phase_control,fdm_amr_seed_phase,fdm_amr_composite_native,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
sha256sum job.sbatch revision.txt output_policy.txt tests/*.py provenance/tools/*.py \
    "$control"/{inputs.sha256,run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} \
    "$baseline/artifacts.sha256" "$reference/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$out/tests
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/fdm_amr_seed_phase_control.py \
    "$control" "$baseline/composite_wave" "$reference/uniform" > phase_control.json
sha256sum --strict --status -c inputs.sha256
sha256sum phase_control.json inputs.sha256 > artifacts.sha256
printf '%s\n' FDM_AMR_SEED_PHASE_CONTROL_MEASURED > COMPLETE
