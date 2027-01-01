#!/bin/bash
#SBATCH --job-name=rar-g451-rotation-age
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:03:00
#SBATCH --no-requeue
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rotation_age_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rotation_age_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_rotation_age.sbatch)
out=$base/analysis/g451_rotation_age_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g451_rotation_age test_g451_rotation_age g451_rotation_extent test_g451_rotation_extent \
            ramses_snapshot_units zoom_paired_ages; do
    show "$name.py" >"$name.py"
done

verify_pair(){
    local src=$base/analysis/g451_pair_update_$1 stage=$2 pin=$3 num=$4 l=$5 q=$6 digest=${7:-}
    local stem=$base/runs/g451_${stage} tail=output_$num/data_$num.h5
    sha256sum "$src"/{artifacts.sha256,COMPLETE,revision.txt,report.json,measurements.json,sources.sha256,snapshots.txt} >>parents.sha256
    (cd "$src"
     test ! -e FAILED
     grep -Fxq "G451_PAIR_VERIFIED $stage" COMPLETE
     grep -Fxq "$pin" revision.txt
     cmp job.sbatch <(git -C "$repo" show "$pin:provenance/tools/g451_pair_update.sbatch")
     grep -Fxq "$stage ${stem}_l_$l/$tail ${stem}_q_$q/$tail" snapshots.txt
     if [[ -n $digest ]]; then
         printf '%s  artifacts.sha256\n' "$digest" | sha256sum --strict --status -c -
     fi
     sha256sum --strict --status -c artifacts.sha256)
}
verify_pair 1899844 extend 778e6a64a60609410ef0a6d7e74fb837e39f47a0 00003 1804770 1804769 \
    4fa62b68508aae16f54e921ff0cc1b9dad6ee3e076da70fe59719c5378ed96bb
verify_pair 1890162 step621 fde0fee293469be4982a24d99b1214a50b88779d 00004 1804836 1804835 \
    9d028acfb360dbcea9b0b2754dcb0044044c59dc94f8a71f34d638fce1bc6874
verify_pair 1914530 z39 8764a176dc621ac37f10b2e28d8b329feb454d72 00005 1913267 1910324
extent=$base/analysis/g451_rotation_extent_1921517
sha256sum "$extent"/{artifacts.sha256,parents.sha256,COMPLETE,revision.txt,rotation.json} >>parents.sha256
(cd "$extent"
 test ! -e FAILED
 grep -Fxq 'G451_ROTATION_EXTENT_VERIFIED z39' COMPLETE
 grep -Fxq '4a61eb1d130e04b4c21eab138018f0a70b522187' revision.txt
 cmp job.sbatch <(git -C "$repo" show 4a61eb1d130e04b4c21eab138018f0a70b522187:provenance/tools/g451_rotation_extent.sbatch)
 sha256sum --strict --status -c artifacts.sha256 parents.sha256
 grep -Fxq "$(sha256sum "$base/analysis/g451_pair_update_1914530/artifacts.sha256")" parents.sha256)
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_rotation_age test_g451_rotation_extent >tests.txt 2>&1
"$py" -sB g451_rotation_age.py "$base/analysis" "$extent/rotation.json" >comparison.json
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 *.py tests.txt comparison.json >artifacts.sha256
echo G451_ROTATION_AGE_VERIFIED >COMPLETE
