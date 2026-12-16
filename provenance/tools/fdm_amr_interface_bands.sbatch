#!/bin/bash
#SBATCH --job-name=rar-fdm-interface-bands
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_interface_bands_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_interface_bands_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
job=${2:?Pass the original interface job ID}
[[ "$job" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_interface_bands.sbatch")
source_run=$base/runs/fdm_amr_interface_$job
(cd "$source_run" && grep -Fxq FDM_AMR_INTERFACE_MEASURED COMPLETE && sha256sum --strict --status -c artifacts.sha256)
root=$base/analysis/fdm_interface_bands_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
sha256sum "$source_run/artifacts.sha256" job.sbatch revision.txt tests/*.py provenance/tools/*.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$root/tests
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/fdm_amr_interface.py \
    "$source_run" 0.0101 --spectral-bands > bands.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 bands.json > artifacts.sha256
echo FDM_INTERFACE_BANDS_MEASURED > COMPLETE
