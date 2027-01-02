#!/bin/bash
#SBATCH --job-name=rar-g451-stellar-watch
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:40:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_watch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_watch_%j.err
# Read-only companion to the original zooms. Can submit only the next measurement.
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 6 && $1 =~ ^[0-9a-f]{40}$ && $2 =~ ^(step621|z(39|29|24|19|14|9|7|4|3|2|1|0))$ ]]
rev=$1 stage=$2 pair=$3 left=$4 right=$5 previous=$6
id=$SLURM_JOB_ID
for n in "$pair" "$left" "$right" "$id";do [[ $n =~ ^[1-9][0-9]*$ ]];done
[[ $previous =~ ^(0|[1-9][0-9]*)$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_stellar_watch.sbatch)
out=$base/analysis/g451_stellar_watch_$id
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Existing paired snapshots only. No simulation, dumps or backups.' >policy.txt
printf '%s\n' "$*" >request.txt
for name in g451_stellar_watch g451_z29_transfer test_g451_stellar_watch peak_qpp_p3_epoch g451_z29_rotation \
    g451_first_rar_observer g451_z49_registration g451_l13_history g451_rotation_extent ramses_snapshot_units;do
    show "$name.py" >"$name.py"
done
for name in g451_rar_epoch g451_resolution;do show "$name.sbatch" >"$name.sbatch";done
sha256sum *.py *.sbatch revision.txt policy.txt request.txt >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_stellar_watch >tests.txt 2>&1
"$py" -sB g451_stellar_watch.py audit "$base" "$@" >audit.json
"$py" -sB g451_stellar_watch.py fields >fields.txt
read -r active pin target child l q <fields.txt
[[ $active =~ ^[01]$ && $pin =~ ^[0-9a-f]{40}$ ]]
args=(audit.json)
touch products.sha256 analysis.log
if [[ $active == 1 || $stage == step621 ]];then
    /bin/bash "$out/g451_rar_epoch.sbatch" "$rev" "$pair" "$pin" >>analysis.log 2>&1
    rar=$base/analysis/g451_rar_epoch_$id
    grep -Fxq "G451_RAR_EPOCH_VERIFIED $stage" "$rar/COMPLETE"
    if [[ $stage == step621 ]];then
        resolution=("$rev" "$stage" "$id" "$rev")
    else
        resolution=("$rev" "$stage" "$pair" "$right" "$pin" "$id")
    fi
    /bin/bash "$out/g451_resolution.sbatch" "${resolution[@]}" >>analysis.log 2>&1
    res=$base/analysis/g451_resolution_$id
    grep -Fxq "G451_RESOLUTION_VERIFIED $stage" "$res/COMPLETE"
    for path in "$rar" "$res";do
        (cd "$path";test ! -e FAILED;sha256sum -c --strict --status artifacts.sha256 inputs.sha256 parents.sha256)
        cmp "$path"/snapshots.txt "$base/analysis/g451_pair_update_$pair/snapshots.txt"
        sha256sum "$path"/{COMPLETE,artifacts.sha256,parents.sha256,inputs.sha256} >>products.sha256
    done
    cmp "$rar/pair.json" "$res/stellar_rar.json"
    args+=("$rar/pair.json" "$rar/epoch_contrasts.json" "$res/resolution.json")
    sha256sum "${args[@]:1}" >>products.sha256
    sha256sum --strict --status -c products.sha256
fi
"$py" -sB g451_stellar_watch.py summary "${args[@]}" >summary.json
sha256sum --strict --status -c inputs.sha256
echo end >next.txt
if [[ $target != end ]];then
    [[ $stage != step621 && $stage != z0 && $target =~ ^z[0-9]+$ ]]
    for n in "$child" "$l" "$q";do [[ $n =~ ^[1-9][0-9]*$ ]];done
    name=rar-g451-stellar-watch-$target
    queued=$(squeue -u "$USER" -h -n "$name" -o "%i")
    [[ -z $queued ]]
    claim=$base/analysis/g451_stellar_watch_pair_$child
    mkdir "$claim"
    echo "$id" >"$claim/parent.txt"
    for key in $(compgen -e);do
        case "$key" in SLURM_*|SLURMD_*|SBATCH_*) unset "$key";;esac
    done
    next=$(sbatch --parsable --kill-on-invalid-dep=yes --job-name="$name" \
        --dependency="afterok:$id:$child" "$out/job.sbatch" "$rev" "$target" "$child" "$l" "$q" "$id")
    [[ $next =~ ^[1-9][0-9]*$ ]]
    echo "$next" >"$claim/job.txt"
    echo "$target $child $next" >next.txt
    scontrol write batch_script "$next" - |cmp - job.sbatch
fi
sha256sum revision.txt job.sbatch inputs.sha256 products.sha256 policy.txt request.txt tests.txt \
    audit.json fields.txt analysis.log summary.json next.txt >artifacts.sha256
echo "G451_STELLAR_WATCH_VERIFIED $stage" >COMPLETE
