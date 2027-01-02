#!/bin/bash
#SBATCH --job-name=rar-g451-resolution
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=6G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_resolution_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_resolution_%j.err
# Read matched hydro outputs. No integration, snapshots or backups.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
stage=$2
[[ $rev =~ ^[0-9a-f]{40}$ && $# -ge 2 && $# -le 6 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_resolution.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
pin=fde0fee293469be4982a24d99b1214a50b88779d
rar_job=; rar_pin=$rev
case $stage in
    extend) [[ $# == 2 ]]; id=1885390; l=1804770; q=1804769; marker=EXTENDED ;;
    step621) [[ $# == 2 || $# == 4 ]]
             id=1890162; l=1804836; q=1804835; marker=STEP621
             rar_job=${3:-}; rar_pin=${4:-$rev} ;;
    z39|z29|z24|z19|z14|z9|z7|z4|z3|z2|z1|z0)
         [[ $# -ge 3 && $3 =~ ^[1-9][0-9]*$ ]]
         [[ $# == 3 || $4 =~ ^[1-9][0-9]*$ ]]
         id=$3; marker=${stage^^}; pin=${5:-$rev}
         rar_job=${6:-}
         [[ $pin =~ ^[0-9a-f]{40}$ ]]
         l=; q=${4:-}
         if [[ $stage == z39 ]];then q=${q:-1907888};fi ;;
    *) exit 2 ;;
esac
pair=$base/analysis/g451_pair_update_$id
out=$base/analysis/g451_resolution_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
grep -Fxq "G451_PAIR_VERIFIED $stage" "$pair/COMPLETE"
grep -Fxq "$pin" "$pair/revision.txt"
cmp "$pair/job.sbatch" <(git -C "$repo" show "$pin:provenance/tools/g451_pair_update.sbatch")
if [[ $stage == extend ]]; then
    echo "10c9c1dd08ef49d90e509bc6ae3a2ec85034a25ed8193f70216291cd0320c321  $pair/artifacts.sha256" |sha256sum --strict --status -c -
fi
(cd "$pair"; sha256sum --strict --status -c artifacts.sha256 sources.sha256)
sha256sum "$pair"/{COMPLETE,artifacts.sha256,sources.sha256,snapshots.txt,report.json} >parents.sha256
read -r sample file_l file_q extra <"$pair/snapshots.txt"
[[ $sample == "$stage" && -z $extra ]]
snapshots=()
for m in l q; do
    key=file_$m
    file=${!key}
    prefix=$base/runs/g451_${stage}_${m}_
    [[ $file == "$prefix"* ]]
    suffix=${file#"$prefix"}
    [[ $suffix =~ ^([1-9][0-9]*)/output_([0-9]{5})/data_([0-9]{5})[.]h5$ ]]
    job=${BASH_REMATCH[1]}; num=${BASH_REMATCH[2]}
    [[ $num == "${BASH_REMATCH[3]}" && ( -z ${!m} || $job == "${!m}" ) ]]
    run=$prefix$job
    grep -Fxq "G451_${marker}_VERIFIED $m" "$run/COMPLETE"
    data=output_$num/data_$num.h5
    test -f "$run/$data" && test ! -L "$run/$data" || exit 1
    for f in summary.json checkpoint.sha256;do
        grep -Fxq "$(sha256sum "$run/$f")" "$pair/sources.sha256"
    done
    (cd "$run"
     grep -Fq "  $data" checkpoint.sha256
     grep -Fq "  output_$num/info_$num.txt" checkpoint.sha256
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    sha256sum "$run"/{COMPLETE,summary.json,artifacts.sha256,checkpoint.sha256} >>parents.sha256
    grep -F "  $data" "$run/checkpoint.sha256" |sed "s|  output_|  $run/output_|" >>snapshots.sha256
    snapshots+=("$run/$data")
done
printf '%s %s %s\n' "$stage" "${snapshots[@]}" >snapshots.txt
cmp snapshots.txt "$pair/snapshots.txt"
cp "$pair/report.json" .
stellar=()
if [[ -n $rar_job ]];then
    [[ $rar_job =~ ^[1-9][0-9]*$ && $rar_pin =~ ^[0-9a-f]{40}$ ]]
    rar=$base/analysis/g451_rar_epoch_$rar_job
    if [[ -f $rar/COMPLETE ]];then
        test ! -e "$rar/FAILED"
        grep -Fxq "G451_RAR_EPOCH_VERIFIED $stage" "$rar/COMPLETE"
        grep -Fxq "$rar_pin" "$rar/revision.txt"
        cmp "$rar/snapshots.txt" snapshots.txt
        cmp "$rar/report.json" report.json
        (cd "$rar"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
        sha256sum "$rar"/{COMPLETE,revision.txt,artifacts.sha256,inputs.sha256,parents.sha256,pair.json} >>parents.sha256
        cp "$rar/pair.json" stellar_rar.json
        stellar=(stellar_rar.json)
    fi
fi
for f in g451_resolution test_g451_resolution g451_repack g451_hilbert lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show "provenance/tools/$f.py" >"$f.py"
done
show patch/cuRamses/hilbert.f90 >hilbert.f90
show provenance/results/g451_l128_1898609/particles.json >particles.json
echo 'd10e3708114a354946d5111e6c770f4427e3faed797312aa69471bfd2090246f  particles.json' |sha256sum --strict --status -c -
sha256sum *.py hilbert.f90 report.json particles.json snapshots.txt snapshots.sha256 parents.sha256 revision.txt job.sbatch "${stellar[@]}" >inputs.sha256
python=/home/kjhan/miniconda3/bin/python
"$python" -sB test_g451_resolution.py >tests.log 2>&1 || { cat tests.log >&2; exit 1; }
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
"$python" -sB g451_resolution.py --workers "$SLURM_CPUS_PER_TASK"
sha256sum --strict --status -c inputs.sha256 parents.sha256 snapshots.sha256
sha256sum job.sbatch revision.txt snapshots.txt snapshots.sha256 parents.sha256 inputs.sha256 tests.log report.json particles.json resolution.json "${stellar[@]}" >artifacts.sha256
echo "G451_RESOLUTION_VERIFIED $stage" >COMPLETE
