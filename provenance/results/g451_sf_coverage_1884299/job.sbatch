#!/bin/bash
#SBATCH --job-name=rar-g451-sf-coverage
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_sf_coverage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_sf_coverage_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_sf_coverage.sbatch)
out=$base/analysis/g451_sf_coverage_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_thermal g451_sf_coverage g451_birth_conditions ramses_snapshot_units lcdm_g205_spatial_refinement_z49; do
    show "tools/$f.py" >"$f.py"
done
prior=g451_region_history_1860287
last=g451_pair_update_1880119
for pair in "$prior/parent_cells.csv.gz" "$prior/region_history.json" "$prior/snapshots.txt" \
    g451_birth_conditions_1860574/conditions.json "$last/measurements.json" "$last/report.json" "$last/snapshots.txt"; do
    f=${pair##*/}
    show "results/$pair" >"$f"
    show "results/${pair%/*}/artifacts.sha256" |grep -F "  $f" |sha256sum --status --strict -c -
    if [[ $f == snapshots.txt ]]; then cat "$f" >>stages.txt; fi
done
mv stages.txt snapshots.txt
while read -r stage l q; do
    for p in "$l" "$q"; do
        if [[ $p == q_only ]]; then continue; fi
        [[ $p == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 && -f $p && ! -L $p ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"
         test -f COMPLETE
         test ! -e FAILED
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
         grep -E '  (effective\.nml|ramses_final3d)$' inputs.sha256 |sha256sum --strict --status -c -)
        sha256sum "$dir"/{checkpoint.sha256,artifacts.sha256,inputs.sha256,summary.json,effective.nml} >>sources.sha256
    done
done <snapshots.txt
sha256sum *.py *.json parent_cells.csv.gz snapshots.txt revision.txt job.sbatch sources.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_sf_coverage.py
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt inputs.sha256 sources.sha256 snapshots.txt coverage.json >artifacts.sha256
echo G451_SF_COVERAGE_VERIFIED >COMPLETE
