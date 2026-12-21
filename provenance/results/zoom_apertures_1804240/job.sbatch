#!/bin/bash
#SBATCH --job-name=rar-zoom-apertures
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_apertures_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_apertures_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_aperture_counts.sbatch)
out=$base/analysis/zoom_apertures_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
src=$base/analysis/target_overlap_1801612
for a in NGC2403 NGC1744 NGC7793 DDO47; do ln -s "$src/$a" "$a"; done
for name in targets.csv summary.json; do show "results/target_overlap_1801612/$name" >"$name"; done
show results/target_overlap_1801612/inputs.sha256 | grep -E '/(center_sensitivity.json|candidate_traces.npz)$' >parents.sha256
test "$(wc -l <parents.sha256)" -eq 8
show results/lcdm_photometric_zoom_1578501/parent_inputs.sha256 | grep '/data_00003.h5$' >>parents.sha256
test "$(wc -l <parents.sha256)" -eq 9
sha256sum --strict --status -c parents.sha256
for g in 434 451 470 487 503 1059; do show "results/zoom_target_grids_1802267/g${g}_l.conf" >"g${g}_l.conf"; done
show tools/zoom_aperture_counts.py >measure.py
sha256sum job.sbatch revision.txt measure.py *conf parents.sha256 targets.csv summary.json >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB measure.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 apertures.csv >artifacts.sha256
echo ZOOM_PARENT_APERTURES_VERIFIED >COMPLETE
