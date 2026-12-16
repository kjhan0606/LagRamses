#!/bin/bash
#SBATCH --job-name=rar-fdm-harmonic-sources
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_harmonic_sources_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_harmonic_sources_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the full revision}
job=${2:?Pass the nonlinear evolution job ID}
[[ "$job" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_nonlinear_sources.sbatch")
source_run=$base/runs/fdm_spatial_convergence_$job
parent=$base/runs/fdm_grafic_phase_1764758
(cd "$source_run" && grep -Fxq FDM_NONLINEAR_FORCE_VERIFIED COMPLETE && sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/fdm_harmonic_sources_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/{check_fdm_clock,check_fdm_grafic_phase,check_grafic_zoom_reader}.py \
    provenance/tools/{fdm_nonlinear_force,fdm_spatial_convergence,fdm_timestep_convergence,fdm_phase_velocity_response,analyze_qumond_spherical_reference}.py | tar -xf -
sha256sum "$source_run/artifacts.sha256" "$parent/signed_modes.json" job.sbatch revision.txt tests/*.py provenance/tools/*.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$out/tests
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/fdm_nonlinear_force.py \
    "$source_run" "$parent" 0.012277424405233901 --split-sources > sources.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.json > artifacts.sha256
echo FDM_NONLINEAR_SOURCES_VERIFIED > COMPLETE
