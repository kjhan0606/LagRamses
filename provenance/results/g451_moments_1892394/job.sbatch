#!/bin/bash
#SBATCH --job-name=rar-g451-moments
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_moments_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_moments_%j.err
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
cmp "$0" <(show tools/g451_moments.sbatch)
out=$base/analysis/g451_moments_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
trap 'echo "$LINENO" >FAILED' ERR
for f in g451_moments lcdm_g205_spatial_refinement_z49 ramses_snapshot_units zoom_paired_ages zoom_gravity_control; do
    show "tools/$f.py" >"$f.py"
done
for f in check_grafic_zoom_reader check_qumond_cosmo_step; do
    git -C "$repo" show "$rev:tests/$f.py" >"$f.py"
done
/home/kjhan/miniconda3/bin/python -sB -c 'import g451_moments'
for pair in g451_tracer_flow_1891897/snapshots.txt g451_tracer_flow_1891897/rates.json g451_fixed_1891706/reference.json; do
    f=${pair##*/}
    show "results/$pair" >"$f"
    show "results/${pair%/*}/artifacts.sha256" |grep -F "  $f" |sha256sum --strict --status -c -
done
check(){
    local d=$1
    (cd "$d"; test ! -e FAILED
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256 logs.sha256)
    sha256sum "$d"/{artifacts.sha256,checkpoint.sha256,logs.sha256,summary.json,rank_0.log} >>sources.sha256
}
args=()
extra=()
case "$2" in
  qumond)
    [[ $# == 2 ]]
    while read -r name l q; do
        [[ $q == "$base"/runs/g451_"$name"_q_*/output_*/data_*.h5 && -f $q && ! -L $q ]]
        dir=$(dirname "$(dirname "$q")")
        grep -Eq '^G451_[A-Z0-9_]+_VERIFIED q$' "$dir/COMPLETE"
        grep -Fq "  ${q#"$dir"/}" "$dir/checkpoint.sha256"
        check "$dir"
    done <snapshots.txt
    ;;
  paired)
    [[ $# == 4 && $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
    old=$base/analysis/g451_moments_$3
    n=$base/runs/g451_fixed_n_$4
    (cd "$old"; grep -Fxq G451_QUMOND_MOMENTS_VERIFIED COMPLETE
     grep -Fxq "$rev" revision.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 sources.sha256)
    cp "$old/moments.json" expected.json
    grep -Fxq G451_FIXED_GAS_VERIFIED "$n/COMPLETE"
    check "$n"
    (cd "$n"; sha256sum --strict --status -c inputs.sha256)
    cmp reference.json "$n/reference.json"
    q=$base/runs/g451_epoch_q_1801899
    cmp "$q/ramses_final3d" "$n/ramses_final3d"
    cmp "$n/effective.nml" <(sed 's/^ use_mond=.true\.$/ use_mond=.false./' "$q/effective.nml")
    for l in {8..12}; do test "$q/ic$l" -ef "$n/ic$l"; done
    sha256sum "$old/artifacts.sha256" "$n/comparison.json" >>sources.sha256
    args=("$n")
    extra=(expected.json)
    ;;
  *) exit 2 ;;
esac
sha256sum *.py rates.json reference.json snapshots.txt revision.txt job.sbatch sources.sha256 "${extra[@]}" >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_moments.py "${args[@]}" |tee diagnostics.txt
sha256sum --status --strict -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt inputs.sha256 sources.sha256 snapshots.txt diagnostics.txt moments.json >artifacts.sha256
echo "G451_${2^^}_MOMENTS_VERIFIED" >COMPLETE
