#!/bin/bash
#SBATCH --job-name=rar-g451-tilt
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_matched_density_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_matched_density_%j.err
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
cmp "$0" <(show tools/g451_matched_density.sbatch)
out=$base/analysis/g451_matched_density_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in lcdm_g434_trace_density g451_matched_density g451_birth_conditions ramses_snapshot_units lcdm_g205_spatial_refinement_z49; do
    show "tools/$f.py" >"$f.py"
done
seed=$base/initial_conditions/g451_seed_pair_1801685
baseline=results/g451_matched_density_1890450
show "$baseline/matched.json" >baseline.json
show "$baseline/artifacts.sha256" |sed -n 's/  matched.json$/  baseline.json/p' |sha256sum --strict --status -c -
ic=g451_trace_ic_models_1802002
ref=g451_sf_coverage_1884299
for pair in g451_region_history_1860287/parent_cells.csv.gz g451_pair_update_1880119/sample.csv.gz \
     "$ic/report.json" "$ic/fields.sha256" "$ref/coverage.json" "$ref/snapshots.txt"; do
    f=${pair##*/}
    show "results/$pair" >"$f"
    show "results/${pair%/*}/artifacts.sha256" |grep -F "  $f" |sha256sum --status --strict -c -
done
grep -E '  [lq]/ics/level_012/ic_(deltab|refmap)$' fields.sha256 >selected.sha256
test "$(wc -l <selected.sha256)" = 4
(cd "$seed"; sha256sum --strict --status -c "$out/selected.sha256")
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
sha256sum *.py *.json sample.csv.gz fields.sha256 selected.sha256 parent_cells.csv.gz snapshots.txt revision.txt job.sbatch sources.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_matched_density.py "$seed"
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt inputs.sha256 sources.sha256 snapshots.txt selected.sha256 matched.json >artifacts.sha256
echo G451_MATCHED_DENSITY_VERIFIED >COMPLETE
