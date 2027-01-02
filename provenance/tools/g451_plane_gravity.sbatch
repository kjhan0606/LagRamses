#!/bin/bash
#SBATCH --job-name=rar-g451-plane-gravity
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_plane_gravity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_plane_gravity_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_plane_gravity.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_plane_gravity_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Use archived plane medians and four text headers only. No snapshots or backups.' >policy.txt
for name in g451_plane_gravity test_g451_plane_gravity ramses_snapshot_units zoom_paired_ages; do
    show "tools/$name.py" >"$name.py"
done
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest -v test_g451_plane_gravity >validation.txt 2>&1
src=$base/analysis/g451_plane_scan_1924027
(cd "$src"
 test ! -e FAILED
 grep -Fxq G451_PLANE_SCAN_VERIFIED COMPLETE
 echo '3cf0df3e7dade85014c105c686c0842144b75bb5da1fc2afa8fd171a0bc74781  artifacts.sha256' | sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
sha256sum "$src"/{COMPLETE,artifacts.sha256,inputs.sha256,parents.sha256} >parents.sha256
show results/g451_background_acceleration_20270101/relative_gravity.json >reference.json
for stage in step621 z39; do
    mkdir "$stage"
    cp "$src/$stage"/{samples.npz,report.json,measurements.json,snapshots.txt} "$stage/"
    cmp "$stage/samples.npz" <(show "results/g451_plane_scan_1924027/measured/$stage/samples.npz")
    read -r epoch left right <"$stage/snapshots.txt"
    [[ $epoch == "$stage" ]]
    for m in l q; do
        path=$left
        if [[ $m == q ]]; then path=$right; fi
        [[ $path == "$base/runs/g451_${stage}_${m}_"*/output_?????/data_?????.h5 ]]
        dir=$(dirname "$path")
        run=$(dirname "$dir")
        info=$(basename "$path" .h5)
        info=info_${info#data_}.txt
        (cd "$run"; test ! -e FAILED; grep -Fxq "$(sha256sum "${dir##*/}/$info")" checkpoint.sha256)
        cp "$dir/$info" "$stage/$m.info"
        sha256sum "$dir/$info" "$run/checkpoint.sha256" >>parents.sha256
    done
done
sha256sum *.py job.sbatch revision.txt policy.txt reference.json step621/* z39/* >inputs.sha256
"$python" -sB g451_plane_gravity.py >gravity.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 parents.sha256 validation.txt gravity.json >artifacts.sha256
echo G451_PLANE_GRAVITY_VERIFIED >COMPLETE
