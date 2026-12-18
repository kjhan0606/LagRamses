#!/bin/bash
#SBATCH --job-name=rar-grid-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_grid_long_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_grid_long_compare_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1;shift
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_grid_long_compare.sbatch")
out=$base/analysis/peak_grid_long_compare_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch;echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{peak_grid_long_compare,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
git -C "$repo" show "$rev:provenance/results/peak_growth_bands_1779486/bands.csv" >reference.csv
sha256sum provenance/tools/*.py reference.csv >inputs.sha256
roots=()
if [[ $# == 2 || $# == 1 ]];then
    level=6
    for id in "$@";do
        d=$base/runs/peak_grid_long_$id
        grep -Fxq "GRID_LONG_VERIFIED $level target" "$d/COMPLETE"
        roots+=("$d")
        level=$((level+1))
    done
else
    test $# = 0
fi
roots+=("$base/runs/peak_parent_qepoch_minmod_minuslong_1777188")
for d in "${roots[@]}";do
    (cd "$d";sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{inputs.sha256,artifacts.sha256} >>inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_grid_long_compare.py "${roots[@]}"
sha256sum -c --strict --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 comparison.csv >artifacts.sha256
echo "GRID_COMPARISON_VERIFIED ${#roots[@]}" >COMPLETE
