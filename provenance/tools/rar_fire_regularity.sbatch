#!/bin/bash
#SBATCH --job-name=rar-fire-regularity
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_regularity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_regularity_%j.err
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
cmp "$0" <(show tools/rar_fire_regularity.sbatch)
out=$base/rar_fire_regularity_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_regularity.py >task.py
ref=$base/rar_fire_fieldcheck_1797011
for dir in "$ref" "$base"/rar_fire_expand_{1797055,1797056,1797057} "$base/rar_fire_native_1796999";do
    for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/${dir##*/}/$h.sha256);done
    (cd "$dir";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    if [[ $dir != "$ref" ]];then
        grep -Fxq NATIVE_APERTURES_VERIFIED "$dir/COMPLETE"
        ln -s "$dir"/m11?_native.npz .
    fi
done
grep -Fxq NATIVE_SOLVER_VERIFIED "$ref/COMPLETE"
show tools/rar_fire_nativefield.py >native.py
cmp native.py "$ref/native.py"
cp "$ref"/{reference.py,stencil.py} .
show tools/rar_fire_nativeview.py >projection.py
show results/rar_fire_nativeview_1797034/views.csv >pilot.csv
sha256sum *.py *.npz pilot.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_REGULARITY_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt catalog.csv projected.csv >artifacts.sha256
echo FIRE_REGULARITY_VERIFIED >COMPLETE
