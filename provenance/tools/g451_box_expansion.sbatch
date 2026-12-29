#!/bin/bash
#SBATCH --job-name=rar-g451-volume
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_box_expansion_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_box_expansion_%j.err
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
cmp "$0" <(show tools/g451_box_expansion.sbatch)
out=$base/analysis/g451_box_expansion_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "All 256^3 centres of four-cell gas spheres in G451. Two ICs and seven existing snapshots. No evolution, field dumps or backups." >policy.txt
for f in g451_expansion g451_box_expansion ramses_snapshot_units lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
parent=g451_expansion_1884603
source_dir=$base/analysis/$parent
show "results/$parent/artifacts.sha256" >reference.sha256
for name in inputs.sha256 expansion.json sources.sha256 seed_fields.sha256 snapshots.txt; do
    show "results/$parent/$name" >"$name"
    grep -F "  $name" reference.sha256 | sha256sum --strict --status -c -
done
mv inputs.sha256 previous.sha256
for name in region_history.json report.json seed.json coverage.json shifts.json registration.json parent_cells.csv.gz; do
    cp "$source_dir/$name" .
    grep -F "  $name" previous.sha256 | sha256sum --strict --status -c -
done
sha256sum --strict --status -c sources.sha256
seed=$base/initial_conditions/g451_seed_pair_1801685
grep -Fq "\"seed\": \"$seed\"" seed.json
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
    previous.sha256 reference.sha256 seed_fields.sha256 sources.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_box_expansion.py
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 sources.sha256 seed_fields.sha256 \
    snapshots.txt census.json >artifacts.sha256
echo G451_BOX_EXPANSION_VERIFIED >COMPLETE
