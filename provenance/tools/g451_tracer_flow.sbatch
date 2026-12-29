#!/bin/bash
#SBATCH --job-name=rar-g451-tagflow
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_tracer_flow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_tracer_flow_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_tracer_flow.sbatch)
out=$base/analysis/g451_tracer_flow_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_tracer_flow lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
for pair in g451_tracer_1891778/snapshots.txt g451_tracer_1891778/history.json; do
    f=${pair##*/}
    show "results/$pair" >"$f"
    show "results/${pair%/*}/artifacts.sha256" |grep -F "  $f" |sha256sum --strict --status -c -
done
stage=$base/initial_conditions/g451_reader_inputs_1801722
(cd "$stage"; sha256sum --strict --status -c artifacts.sha256)
grep -E '  [lq]/ic12/ic_(refmap|deltab|velb[xyz])$' "$stage/views.sha256" >selected.sha256
test "$(wc -l <selected.sha256)" == 10
(cd "$stage"; sha256sum --strict --status -c "$out/selected.sha256")
while read -r name l q; do
    for p in "$l" "$q"; do
        if [[ $p == q_only ]]; then continue; fi
        [[ $p == "$base"/runs/g451_"$name"_*/output_*/data_*.h5 && -f $p && ! -L $p ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"; test -f COMPLETE; test ! -e FAILED
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        sha256sum "$dir"/{artifacts.sha256,checkpoint.sha256,summary.json} >>sources.sha256
        if [[ $name == epoch ]]; then
            (cd "$dir"; grep -Fxq "$(sha256sum initial.json)" inputs.sha256)
            sha256sum "$dir/initial.json" >>sources.sha256
        fi
    done
done <snapshots.txt
sha256sum *.py history.json selected.sha256 sources.sha256 snapshots.txt revision.txt job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_tracer_flow.py "$stage"
sha256sum --status --strict -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt inputs.sha256 sources.sha256 snapshots.txt selected.sha256 rates.json >artifacts.sha256
echo G451_TRACER_FLOW_VERIFIED >COMPLETE
