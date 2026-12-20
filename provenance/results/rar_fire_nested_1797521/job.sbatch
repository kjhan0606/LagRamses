#!/bin/bash
#SBATCH --job-name=rar-fire-nested
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_nested_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_nested_%j.err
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
cmp "$0" <(show tools/rar_fire_nested.sbatch)
out=$base/rar_fire_nested_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_nested.py >task.py
src=$base/rar_fire_motion_1797467
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_fire_motion_1797467/$h.sha256);done
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq FIRE_MOTION_VERIFIED "$src/COMPLETE"
cp "$src"/{native,reference,stencil}.py .
ln -s "$src"/{m11c,m11v}.npz .
show results/rar_fire_mhdfield_1797369_1/fields.csv >m11c_fields.csv
show results/rar_fire_mhdfield_1797369_2/fields.csv >m11v_fields.csv
show results/rar_fire_extended_1797098/extended.csv >m11b_fields.csv
show results/rar_fire_blur_1797507/paired.csv >paired.csv
src=$base/rar_fire_localrar_1797323
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_fire_localrar_1797323/$h.sha256);done
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq FIRE_LOCAL_VERIFIED "$src/COMPLETE"
ln -s "$src"/m11b_native.npz m11b.npz
sha256sum *.py *.csv *.npz revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_NESTED_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt controls.csv tests.csv summary.csv >artifacts.sha256
echo FIRE_NESTED_VERIFIED >COMPLETE
