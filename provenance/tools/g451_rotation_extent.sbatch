#!/bin/bash
#SBATCH --job-name=rar-g451-rotation-extent
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rotation_extent_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rotation_extent_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
pair=$2
pair_rev=$3
stage=$4
[[ $# == 4 && $rev =~ ^[a-f0-9]{40}$ && $pair =~ ^[1-9][0-9]*$ && \
    $pair_rev =~ ^[a-f0-9]{40}$ && $stage =~ ^(step621|z[0-9]+)$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_rotation_extent.sbatch)
src=$base/analysis/g451_pair_update_$pair
(cd "$src"
 test ! -e FAILED
 grep -Fxq "G451_PAIR_VERIFIED $stage" COMPLETE
 grep -Fxq "$pair_rev" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$pair_rev:provenance/tools/g451_pair_update.sbatch")
 sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/g451_rotation_extent_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g451_rotation_extent test_g451_rotation_extent ramses_snapshot_units zoom_paired_ages; do
    show "$name.py" >"$name.py"
done
sha256sum "$src"/{artifacts.sha256,COMPLETE,revision.txt,report.json,measurements.json} >parents.sha256
module purge
module load intel/compiler/2025.3.0
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_rotation_extent >tests.txt 2>&1
"$py" -sB g451_rotation_extent.py "$src" "$stage" >rotation.json
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 *.py tests.txt rotation.json >artifacts.sha256
echo "G451_ROTATION_EXTENT_VERIFIED $stage" >COMPLETE
