#!/bin/bash
#SBATCH --job-name=rar-fdm-spatial-report
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_spatial_report_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_spatial_report_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
job=$2
[[ "$job" =~ ^[0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_spatial_report.sbatch")
root=$base/runs/fdm_spatial_convergence_$job
temporal=$base/runs/fdm_timestep_convergence_1765033
parent=$base/runs/fdm_grafic_phase_1764758
out=$base/analysis/fdm_spatial_report_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/{check_fdm_clock,check_fdm_grafic_phase,check_grafic_zoom_reader}.py \
    provenance/tools/{fdm_spatial_convergence,fdm_timestep_convergence,fdm_phase_velocity_response,analyze_qumond_spherical_reference}.py | tar xf -
(cd "$root"; sha256sum --strict --status -c inputs.sha256)
(cd "$temporal"; grep -Fxq FDM_TIMESTEP_CONVERGENCE_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
sha256sum job.sbatch revision.txt provenance/tools/*.py tests/*.py \
    "$temporal/artifacts.sha256" "$root/inputs.sha256" > inputs.sha256
for frame in synchronous count; do
    for n in 64 128; do
        dir=$root/${frame}_$n
        grep -Fq 'Run completed' "$dir/run.log"
        grep -Fq 'FFT direct solve DONE' "$dir/run.log"
        if grep -Eiq 'FDM WARNING|ERROR:|failed to converge|NaN/Inf detected|Aborting' "$dir/run.log"; then exit 1; fi
        test -z "$(find "$dir" -maxdepth 1 -name 'backup_[0-9]*' -print -quit)"
        test "$(find "$dir" -maxdepth 1 -type d -name 'output_[0-9]*' | wc -l)" -eq 2
        cap=100663296
        if ((n == 128)); then cap=704643072; fi
        for number in 00001 00002; do
            test -f "$dir/output_$number/COMPLETE"
            test "$(stat -c %s "$dir/output_$number/data_$number.h5")" -le "$cap"
            sha256sum "$dir/output_$number"/{COMPLETE,data_$number.h5} >> inputs.sha256
        done
        sha256sum "$dir"/{run.log,effective.nml} >> inputs.sha256
    done
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$out/tests
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/fdm_spatial_convergence.py \
    report "$root" "$temporal" "$parent" 0.012277424405233901 > convergence.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 convergence.json > artifacts.sha256
printf '%s\n' FDM_SPATIAL_REPORT_VERIFIED > COMPLETE
