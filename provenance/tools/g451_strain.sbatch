#!/bin/bash
#SBATCH --job-name=rar-g451-strain
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_strain_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_strain_%j.err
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
cmp "$0" <(show tools/g451_strain.sbatch)
out=$base/analysis/g451_strain_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_strain g451_compression g451_wave_pair lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49 ramses_snapshot_units zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
for pair in g451_compression_1891173/snapshots.txt g451_compression_1891173/compression.json g451_matched_density_1890562/matched.json g451_region_history_1860287/parent_cells.csv.gz; do
    f=${pair##*/}
    show "results/$pair" >"$f"
    show "results/${pair%/*}/artifacts.sha256" |grep -F "  $f" |sha256sum --strict --status -c -
done
/home/kjhan/miniconda3/bin/python -sB -c 'import g451_strain'
seed=$base/initial_conditions/g451_seed_pair_1801685
runs=$base/runs
mode=$2
echo "$mode" >mode.txt
case "$mode" in
    history)
        show results/g451_compression_1891173/selected.sha256 >selected.sha256
        test "$(wc -l <selected.sha256)" = 10
        (cd "$seed"; sha256sum --strict --status -c "$out/selected.sha256")
        echo 'initial initial initial' >pairs.txt
        cat snapshots.txt >>pairs.txt ;;
    control)
        n=$runs/g451_fixed_n_1891724
        q=$runs/g451_epoch_q_1801899
        grep -Fxq G451_FIXED_GAS_VERIFIED "$n/COMPLETE"
        cmp "$n/ramses_final3d" "$q/ramses_final3d"
        cmp "$n/effective.nml" <(sed 's/^ use_mond=.true\.$/ use_mond=.false./' "$q/effective.nml")
        for l in {8..12}; do test "$q/ic$l" -ef "$n/ic$l"; done
        echo "control $n/output_00001/data_00001.h5 $q/output_00001/data_00001.h5" >pairs.txt ;;
    step621|z39)
        if [[ $mode == step621 ]]; then l=1804836; q=1804835; num=00004
        else
            [[ $# == 2 || ( $# == 3 && $3 =~ ^[1-9][0-9]*$ ) ]]
            l=1804895; q=${3:-1907888}; num=00005
        fi
        snap=output_$num/data_$num.h5
        echo "$mode $runs/g451_${mode}_l_$l/$snap $runs/g451_${mode}_q_$q/$snap" >pairs.txt ;;
    *) exit 2 ;;
esac
while read -r name l q; do
    if [[ $name == initial ]]; then continue; fi
    for p in "$l" "$q"; do
        if [[ $p == q_only ]]; then continue; fi
        [[ $p == "$runs"/g451_*/output_*/data_*.h5 && -f $p && ! -L $p ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"; test -s COMPLETE; test ! -e FAILED
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        grep -Fq "  ${p#"$dir"/}" "$dir/checkpoint.sha256"
        sha256sum "$dir"/{artifacts.sha256,checkpoint.sha256,summary.json} >>sources.sha256
    done
done <pairs.txt
sha256sum *.py compression.json matched.json parent_cells.csv.gz sources.sha256 mode.txt pairs.txt snapshots.txt revision.txt job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_strain.py "$seed" "$mode" |tee diagnostics.txt
sha256sum --status --strict -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt inputs.sha256 sources.sha256 mode.txt pairs.txt diagnostics.txt rates.json >artifacts.sha256
if [[ $mode == history ]]; then sha256sum selected.sha256 >>artifacts.sha256; fi
echo G451_STRAIN_VERIFIED >COMPLETE
