#!/bin/bash
#SBATCH --job-name=rar-g451-refine
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_refine_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_refine_%j.err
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
cmp "$0" <(show tools/g451_refine.sbatch)
out=$base/analysis/g451_refine_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
trap 'echo "$LINENO" >FAILED' ERR
echo "Level 12 gas and particle refinement terms from three G451 snapshots. No evolution, new snapshots or backups." >policy.txt
for f in g451_refine g451_birth_conditions ramses_snapshot_units lcdm_g205_spatial_refinement_z49; do
    show "tools/$f.py" >"$f.py"
done
parent=g451_sf_coverage_1884299
for file in snapshots.txt sources.sha256 coverage.json; do
    show "results/$parent/$file" >"$file"
    show "results/$parent/artifacts.sha256" | grep -F "  $file" | sha256sum --strict --status -c -
done
grep -E '/runs/g451_(extend|step621)_' sources.sha256 >selected.sha256
test "$(wc -l <selected.sha256)" -eq 15
sha256sum --strict --status -c selected.sha256
while read -r stage l q; do
    [[ "$stage" == extend || "$stage" == step621 ]] || continue
    for path in "$l" "$q"; do
        [[ "$path" != q_only ]] || continue
        [[ "$path" == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 && -f "$path" && ! -L "$path" ]]
        dir=$(dirname "$(dirname "$path")")
        (cd "$dir"
         test -f COMPLETE; test ! -e FAILED
         grep -Fq "  $(basename "$(dirname "$path")")/$(basename "$path")" checkpoint.sha256
         sha256sum --strict --status -c checkpoint.sha256 artifacts.sha256
         grep -E '  rank_0.log$' logs.sha256 |sha256sum --strict --status -c -)
        sha256sum "$dir"/{ramses_final3d,rank_0.log} >>decks.sha256
    done
done <snapshots.txt
sha256sum *.py job.sbatch revision.txt policy.txt snapshots.txt coverage.json sources.sha256 selected.sha256 decks.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_refine.py
sha256sum --strict --status -c inputs.sha256 selected.sha256 decks.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 selected.sha256 decks.sha256 snapshots.txt refine.json >artifacts.sha256
echo G451_REFINE_VERIFIED >COMPLETE
