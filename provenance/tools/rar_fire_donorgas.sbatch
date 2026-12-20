#!/bin/bash
#SBATCH --job-name=rar-fire-dgas
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_donorgas_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_donorgas_%j.err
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
cmp "$0" <(show tools/rar_fire_donorgas.sbatch)
out=$base/rar_fire_donorgas_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Existing static FIRE fields. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_donorgas.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
use rar_fire_donors_1797748
use rar_p2_fireedge_1797495
use rar_p2_fireqfield_1797205
cp "$base/rar_fire_donors_1797748"/{core,m11c,m11q,m11v,results}.csv .
cp "$base/rar_p2_fireqfield_1797205"/{native,projection,reference,regular,stencil}.py .
cp "$base/rar_p2_fireedge_1797495"/{oldviews,m11q_views,m11v_views,m11c_views}.csv .
ln -s "$base/rar_p2_fireedge_1797495"/m11?.npz .
show results/rar_fire_motion_1797467/rings.csv >rings.csv
sha256sum *.py *.csv *.npz revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_DONOR_GAS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt angles.csv rotation.csv rates.csv >artifacts.sha256
echo FIRE_DONOR_GAS_VERIFIED >COMPLETE
