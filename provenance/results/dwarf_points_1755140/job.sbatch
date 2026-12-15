#!/bin/bash
#SBATCH --job-name=rar-dwarf-points
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_points_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_points_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
root=/gpfs/kjhan/RAR_QUMOND/analysis/dwarf_points_${SLURM_JOB_ID:?}
rev=${1:?Full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/test_dwarf_zoom_points.sbatch")
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
git -C "$repo" archive "$rev" provenance/tools/{test_dwarf_zoom_points,lcdm_photometric_zoom_points,rar_dwarf_ids,lcdm_z0_candidate_lagrangian_trace,lcdm_z0_center_sensitivity}.py provenance/results/lcdm_photometric_zoom_1578501 | tar -xf -
(cd provenance/results/lcdm_photometric_zoom_1578501; sha256sum -c --status results.sha256)
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -m compileall -q provenance/tools
srun -n1 "$py" provenance/tools/test_dwarf_zoom_points.py > report.txt
sha256sum report.txt revision.txt job.sbatch > artifacts.sha256
echo DWARF_POINTS_VERIFIED > COMPLETE
