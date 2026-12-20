#!/bin/bash
#SBATCH --job-name=rar-fire-nativefield
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_nativefield_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_nativefield_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_fire_nativefield.sbatch)
out=$base/rar_fire_nativefield_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Native FIRE apertures. CPU full-volume post-processing. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_fire_native_1796999
ref=$base/rar_fire_fieldcheck_1797011
for dir in "$src" "$ref";do
    for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/${dir##*/}/$h.sha256);done
    (cd "$dir";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
grep -Fxq NATIVE_APERTURES_VERIFIED "$src/COMPLETE"
grep -Fxq NATIVE_SOLVER_VERIFIED "$ref/COMPLETE"
ln -s "$src"/m11?_native.npz .
show tools/rar_fire_nativefield.py >task.py
cmp task.py "$ref/native.py"
cp "$ref"/{reference.py,stencil.py} .
sha256sum *.py *.npz revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_NATIVE_FIELD_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt rings.csv >artifacts.sha256
echo FIRE_NATIVE_FIELD_VERIFIED >COMPLETE
