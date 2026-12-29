#!/bin/bash
#SBATCH --job-name=rar-g451-six
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_six_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_six_%j.err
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
cmp "$0" <(source_at_revision tools/g451_six.sbatch)
out=$base/analysis/g451_six_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Six fixed parent traces on the G451 gas maps at z=58.83 and Q at z=48.98. No evolution, dumps or backups." >policy.txt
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
for f in report.json region_history.json seed.json coverage.json expansion.json shifts.json registration.json parent_cells.csv.gz; do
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
for f in g451_box_expansion g451_gas_peaks g451_six; do
    source_at_revision "tools/$f.py" >"$f.py"
done
src=$base/analysis/target_overlap_1801612
source_at_revision results/target_overlap_1801612/artifacts.sha256 >target_ref.sha256
(cd "$src"; grep -Fxq PARENT_TARGET_OVERLAP_MEASURED COMPLETE
    sha256sum --strict --status -c "$out/target_ref.sha256" inputs.sha256)
cp "$src/targets.csv" .
cp "$src/inputs.sha256" target_inputs.sha256
for a in NGC2403 NGC1744 NGC7793 DDO47; do ln -s "$src/$a" "$a"; done
sha256sum --strict --status -c target_inputs.sha256
grep -E '^(extend|step621) ' parent_snapshots.txt >snapshots.txt
[[ $(wc -l <snapshots.txt) == 2 ]]
grep -E '/runs/g451_(extend|step621)_' parent_sources.sha256 >sources.sha256
[[ $(wc -l <sources.sha256) == 15 ]]
sha256sum --strict --status -c sources.sha256
while read -r stage l q; do
    for p in "$l" "$q"; do
        if [[ $p == q_only && $stage == step621 ]]; then continue; fi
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
    target*.sha256 targets.csv parent_*.sha256 parent_*.txt reference.sha256 sources.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_six.py
sha256sum --strict --status -c inputs.sha256 sources.sha256 target_inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 sources.sha256 targets.csv target_inputs.sha256 \
    snapshots.txt sampling.json >artifacts.sha256
echo G451_SIX_VERIFIED >COMPLETE
