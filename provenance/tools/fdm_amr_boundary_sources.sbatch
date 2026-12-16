#!/bin/bash
#SBATCH --job-name=rar-fdm-boundary-sources
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_boundary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_boundary_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
wave=$base/runs/fdm_amr_wave_1766056
spatial=$base/runs/fdm_amr_spatial_1766018
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_boundary_sources.sbatch")
(cd "$wave" && grep -Fxq FDM_AMR_WAVE_CONTROLS_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
(cd "$spatial" && grep -Fxq FDM_AMR_SPATIAL_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
root=$base/runs/fdm_amr_boundary_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_boundary_sources,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
sha256sum "$wave"/{artifacts.sha256,controls.json} "$spatial/artifacts.sha256" \
    job.sbatch revision.txt tests/*.py provenance/tools/*.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$root/tests
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/fdm_amr_boundary_sources.py "$wave" 0.0101 > boundary.json
sha256sum --strict --status -c inputs.sha256
sha256sum boundary.json inputs.sha256 > artifacts.sha256
echo FDM_AMR_BOUNDARY_SOURCES_MEASURED > COMPLETE
