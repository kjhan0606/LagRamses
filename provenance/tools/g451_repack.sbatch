#!/bin/bash
#SBATCH --job-name=rar-g451-repack
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_repack_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_repack_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
rev=$1
model=$2
ranks=$3
[[ $rev =~ ^[0-9a-f]{40}$ && $ranks =~ ^(32|64|128|256|512)$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_repack.sbatch)
case $model in
 q) id=1804769; marker=e9a43e9f929825374156f75a435a5a870b18f934f8e197f7ffdeeb136e067433
    checkpoint=7f10f71d06ae1384059b60abf6040cf614aca74aa666f70279e2e33d969ee795 ;;
 l) id=1804770; marker=879004b982502080b9df10c0e06cdb107e65ddcf389db8aa472a23551265c285
    checkpoint=5c2670baf65b6bb1b55685ed5bfd46622b6cc91100ddc68adafaae4f9f4ed632 ;;
 *) exit 2 ;;
esac
src=$base/runs/g451_extend_${model}_$id
out=$base/analysis/g451_repack_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
show g451_repack.py >g451_repack.py
show g451_hilbert.py >g451_hilbert.py
git -C "$repo" show "$rev:patch/cuRamses/hilbert.f90" >hilbert.f90
cmp hilbert.f90 <(git -C "$repo" show 057190887c8c7136747de8c7921b309fee187268:patch/cuRamses/hilbert.f90)
printf '%s  %s\n' "$marker" "$src/artifacts.sha256" "$checkpoint" "$src/checkpoint.sha256" >parents.sha256
sha256sum --strict --status -c parents.sha256
(cd "$src"; test ! -e FAILED; grep -Fxq "G451_EXTENDED_VERIFIED $model" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
ln -s "$src/output_00003" original
free=$(df -B1 --output=avail .|tail -1)
bytes=$(stat -c %s original/data_00003.h5)
test "$free" -gt "$((2*bytes+4294967296))"
cat >policy.txt <<EOF
Repartition existing pre-stellar G451 checkpoint from $src for $model at $ranks ranks.
Input $bytes bytes. One new temporary restart copy at z=58.832 (estimate $bytes bytes), no evolution or new physical epoch.
No RAMSES snapshots or backups. $free bytes free. Original read only.
EOF
cat policy.txt
sha256sum job.sbatch revision.txt policy.txt *.py hilbert.f90 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_repack.py "$model" "$ranks" |tee checks.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum output_00003/{data_00003.h5,info_00003.txt,COMPLETE} >checkpoint.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 parents.sha256 fields.json layout.json checks.txt checkpoint.sha256 >artifacts.sha256
echo "G451_REPACK_VERIFIED_${model}_$ranks" >COMPLETE
