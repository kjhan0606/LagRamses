#!/bin/bash
#SBATCH --job-name=rar-g451-peaks
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_gas_peaks_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_gas_peaks_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $rev =~ ^[0-9a-f]{40}$ ]]
source_at_revision(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(source_at_revision tools/g451_gas_peaks.sbatch)
out=$base/analysis/g451_gas_peaks_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "G451 at z=99 and 58.83. Read both base ICs and the two extend checkpoints. No evolution, snapshots, or backups. Compact tables only." >policy.txt
parent=g451_box_expansion_1885302
test -f "$base/analysis/$parent/COMPLETE"
source_at_revision "results/$parent/artifacts.sha256" >reference.sha256
for f in inputs.sha256 sources.sha256 seed_fields.sha256 snapshots.txt census.json; do
    source_at_revision "results/$parent/$f" >"$f"
    grep -F "  $f" reference.sha256 | sha256sum --strict --status -c -
done
mv inputs.sha256 parent_inputs.sha256
mv sources.sha256 parent_sources.sha256
mv snapshots.txt parent_snapshots.txt
for f in region_history.json seed.json coverage.json expansion.json shifts.json registration.json parent_cells.csv.gz; do
    cp "$base/analysis/$parent/$f" .
    grep -F "  $f" parent_inputs.sha256 | sha256sum --strict --status -c -
done
source_at_revision "results/$parent/revision.txt" >parent_revision.txt
parent_rev=$(cat parent_revision.txt)
[[ $parent_rev =~ ^[0-9a-f]{40}$ ]]
for f in g451_expansion ramses_snapshot_units lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages; do
    git -C "$repo" show "$parent_rev:provenance/tools/$f.py" >"$f.py"
    grep -F "  $f.py" parent_inputs.sha256 | sha256sum --strict --status -c -
done
for f in g451_box_expansion g451_gas_peaks; do
    source_at_revision "tools/$f.py" >"$f.py"
done
seed=$base/initial_conditions/g451_seed_pair_1801685
grep -Fq "\"seed\": \"$seed\"" seed.json
(cd "$seed"; sha256sum --strict --status -c "$out/seed_fields.sha256")
grep '^extend ' parent_snapshots.txt >snapshots.txt
[[ $(wc -l <snapshots.txt) == 1 ]]
grep '/runs/g451_extend_' parent_sources.sha256 >sources.sha256
[[ $(wc -l <sources.sha256) == 10 ]]
sha256sum --strict --status -c sources.sha256
read -r stage l q <snapshots.txt
for p in "$l" "$q"; do
    [[ "$p" == "$base"/runs/g451_extend_*/output_00003/data_00003.h5 && -f "$p" && ! -L "$p" ]]
    dir=$(dirname "$(dirname "$p")")
    (cd "$dir"
     test -f COMPLETE
     test ! -e FAILED
     grep -Fq "  ${p#"$dir"/}" checkpoint.sha256
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
done
sha256sum *.py *.json parent_cells.csv.gz snapshots.txt revision.txt job.sbatch policy.txt \
    parent_*.sha256 parent_*.txt reference.sha256 seed_fields.sha256 sources.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_gas_peaks.py
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 sources.sha256 seed_fields.sha256 \
    snapshots.txt catalogue.json peaks.csv.gz joint.json.gz >artifacts.sha256
echo G451_GAS_PEAKS_VERIFIED >COMPLETE
