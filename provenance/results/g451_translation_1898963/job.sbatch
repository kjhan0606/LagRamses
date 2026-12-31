#!/bin/bash
#SBATCH --job-name=rar-g451-translate
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_translation_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_translation_%j.err
# Read-only analysis of previously scheduled gas fields. No evolution or dumps.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
seed=$base/initial_conditions/g451_seed_pair_1801685
rev=$1
mode=$2
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ && ( $mode == history || $mode == control ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_translation.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_translation_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
for name in g451_translation test_g451_translation lcdm_g205_spatial_refinement_z49 \
            lcdm_g434_trace_density zoom_paired_ages ramses_snapshot_units; do
    show "tools/$name.py" >"$name.py"
done
stage(){
    show "results/$1/$2" >"$2"
    show "results/$1/artifacts.sha256" |awk -v name="$2" '$2==name' |sha256sum --strict --status -c -
}
stage g451_region_history_1860287 parent_cells.csv.gz
stage g451_fixed_1891706 reference.json
stage g451_sf_coverage_1884299 snapshots.txt
stage g451_sf_coverage_1884299 sources.sha256
mv snapshots.txt production.txt
sha256sum --strict --status -c sources.sha256
show results/g451_aperture_history_1898861/parents.sha256 |grep -F "  $seed/" >parents.sha256
test "$(wc -l <parents.sha256)" = 3
sha256sum --strict --status -c parents.sha256
grep -E '  [lq]/ics/(level_008/ic_(deltab|velb[xyz])|level_009/ic_refmap)$' "$seed/fields.sha256" >selected.sha256
test "$(wc -l <selected.sha256)" = 10
(cd "$seed"; sha256sum --strict --status -c "$out/selected.sha256")
if [[ $mode == history ]];then
    awk '$1=="epoch" || $1=="resume" || $1=="extend"' production.txt >snapshots.txt
else
    q=$base/runs/g451_epoch_q_1801899
    n=$base/runs/g451_fixed_n_1891724
    pair=$base/analysis/g451_moments_1892430
    grep -Fxq G451_PAIRED_MOMENTS_VERIFIED "$pair/COMPLETE"
    grep -Fxq G451_FIXED_GAS_VERIFIED "$n/COMPLETE"
    (cd "$pair"; sha256sum --strict --status -c artifacts.sha256 sources.sha256)
    (cd "$n"; sha256sum --strict --status -c inputs.sha256)
    cmp reference.json "$n/reference.json"
    cmp "$q/ramses_final3d" "$n/ramses_final3d"
    cmp "$n/effective.nml" <(sed 's/^ use_mond=.true\.$/ use_mond=.false./' "$q/effective.nml")
    for level in {8..12}; do test "$q/ic$level" -ef "$n/ic$level"; done
    echo "epoch $q/output_00001/data_00001.h5 $n/output_00001/data_00001.h5" >snapshots.txt
    sha256sum "$pair"/{COMPLETE,artifacts.sha256,sources.sha256} "$n/comparison.json" >>parents.sha256
fi
while read -r stage a b; do
    for p in "$a" "$b"; do
        [[ $p == "$base"/runs/g451_*/output_*/data_*.h5 && -f $p && ! -L $p ]]
        root=$(dirname "$(dirname "$p")")
        (cd "$root"; test -s COMPLETE; test ! -e FAILED
         grep -Fq "  ${p#"$root"/}" checkpoint.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        sha256sum "$root"/{COMPLETE,artifacts.sha256,summary.json,checkpoint.sha256} >>parents.sha256
    done
done <snapshots.txt
sha256sum *.py *.json sources.sha256 selected.sha256 production.txt parent_cells.csv.gz \
    revision.txt job.sbatch mode.txt snapshots.txt >inputs.sha256
python=/home/kjhan/miniconda3/bin/python
"$python" -sB test_g451_translation.py >tests.log 2>&1 || { cat tests.log >&2;exit 1; }
"$python" -sB g451_translation.py "$seed" "$mode"
sha256sum --strict --status -c inputs.sha256 parents.sha256 sources.sha256
sha256sum revision.txt job.sbatch mode.txt inputs.sha256 parents.sha256 sources.sha256 \
    selected.sha256 snapshots.txt tests.log conditional.csv selection.json >artifacts.sha256
echo "G451_TRANSLATION_VERIFIED $mode" >COMPLETE
