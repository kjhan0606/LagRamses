#!/bin/bash
#SBATCH --job-name=rar-fdm-poisson-background
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_poisson_background_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_poisson_background_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
tool=provenance/tools/fdm_amr_poisson_background
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
old=$base/runs/fdm_amr_composite_native_1766242
new=$base/runs/fdm_amr_seed_phase_control_1766319
ref=$base/runs/fdm_amr_uniform_reference_1766179
validation=$base/analysis/fdm_amr_seed_phase_reanalysis_1766333
for run in "$old" "$ref" "$validation"; do
    (cd "$run"; sha256sum --strict --status -c artifacts.sha256)
done
(cd "$validation"; sha256sum --strict --status -c inputs.sha256)
grep -Fxq FDM_AMR_SEED_PHASE_CONTROL_MEASURED "$validation/COMPLETE"
flags=()
if [[ $# == 2 ]]; then
    [[ "$2" =~ ^[1-9][0-9]*$ ]]
    new=$base/runs/fdm_amr_seed_phase_control_$2
    (cd "$new"; grep -Fxq FDM_AMR_SEED_PHASE_CONTROL_MEASURED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    flags=(--verify-corrected)
fi
out=$base/analysis/fdm_amr_poisson_background_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Infer the Poisson source background from existing snapshots. No simulation or new snapshot.' > output_policy.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_poisson_background,fdm_amr_seed_phase_control,fdm_amr_seed_phase,fdm_amr_composite_native,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
sha256sum job.sbatch revision.txt output_policy.txt tests/*.py provenance/tools/*.py \
    "$old/artifacts.sha256" "$ref/artifacts.sha256" "$validation/artifacts.sha256" > inputs.sha256
if (( ${#flags[@]} )); then
    sha256sum "$new/artifacts.sha256" >> inputs.sha256
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$out/tests
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" \
    "$old/composite_wave" "$new" "$ref/uniform" "${flags[@]}" > background.json
sha256sum --strict --status -c inputs.sha256
sha256sum background.json inputs.sha256 > artifacts.sha256
printf '%s\n' FDM_AMR_POISSON_BACKGROUND_MEASURED > COMPLETE
