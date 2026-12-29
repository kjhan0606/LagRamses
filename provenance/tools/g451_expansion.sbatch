#!/bin/bash
#SBATCH --job-name=rar-g451-expand
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_expansion_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_expansion_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_expansion.sbatch)
out=$base/analysis/g451_expansion_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "G451 gas expansion at fixed sites. Seven existing checkpoints and two initial base grids. No evolution, snapshots, backups or field dumps." >policy.txt
for f in g451_expansion ramses_snapshot_units lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
stage(){
    local parent=$1 name=$2 dest=${3:-$2}
    show "results/$parent/$name" >"$dest"
    show "results/$parent/artifacts.sha256" | awk -v f="$name" -v dest="$dest" '$2==f{print $1 "  " dest}' |
        sha256sum --strict --status -c -
}
stage g434_parent_peak_registration_1766875 registration.json
stage qumond_peak_l13_ic_1768731 registration.json shifts.json
stage g451_trace_ic_models_1802002 report.json seed.json
stage g451_trace_ic_models_1802002 fields.sha256
stage g451_region_history_1860287 region_history.json
stage g451_region_history_1860287 parent_cells.csv.gz
stage g451_pair_update_1880119 report.json
stage g451_pair_update_1880119 measurements.json
for f in coverage.json snapshots.txt sources.sha256; do stage g451_sf_coverage_1884299 "$f"; done
sha256sum --strict --status -c sources.sha256
seed=$base/initial_conditions/g451_seed_pair_1801685
grep -Fq "\"seed\": \"$seed\"" seed.json
grep -E '  [lq]/ics/level_008/ic_(deltab|velb[xyz])$' fields.sha256 >seed_fields.sha256
test "$(awk 'END{print NR}' seed_fields.sha256)" = 8
(cd "$seed"; sha256sum --strict --status -c "$out/seed_fields.sha256")
while read -r stage l q; do
    for p in "$l" "$q"; do
        if [[ $p == q_only ]]; then continue; fi
        [[ "$p" == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 && -f "$p" && ! -L "$p" ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"
         test -f COMPLETE
         test ! -e FAILED
         grep -Fq "  ${p#"$dir"/}" checkpoint.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    done
done <snapshots.txt
sha256sum *.py *.json parent_cells.csv.gz snapshots.txt revision.txt job.sbatch policy.txt \
    fields.sha256 seed_fields.sha256 sources.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_expansion.py
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 sources.sha256 seed_fields.sha256 \
    snapshots.txt expansion.json >artifacts.sha256
echo G451_EXPANSION_VERIFIED >COMPLETE
