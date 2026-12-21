#!/bin/bash
#SBATCH --job-name=rar-jstars
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --array=0-7%3
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_jointstars_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_jointstars_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_jointstars.sbatch)
out=$base/rar_fire_jointstars_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Measure joint stellar Jeans moments in fixed FIRE-2 fields. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_fire_jointstars.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_donorgas_1797763
use "$d"
grep -Fxq FIRE_DONOR_GAS_VERIFIED "$base/$d/COMPLETE"
names=(m11b m11c m11d m11e m11h m11i m11q m11v)
host=${names[SLURM_ARRAY_TASK_ID]}
echo "$host" >host.txt
cp "$base/$d"/{native,reference,stencil}.py .
cmp native.py <(show tools/rar_fire_nativefield.py)
ln -s "$base/$d/$host.npz" particles.npz
show results/rar_fire_hostpairs_1798606/windows.csv >windows.csv
show results/rar_fire_radtransfer_1799386_$SLURM_ARRAY_TASK_ID/profiles.csv >archive.csv
prev=rar_fire_zstars_1799617_$SLURM_ARRAY_TASK_ID
use "$prev"
grep -Fxq STELLAR_VERTICAL_VERIFIED "$base/$prev/COMPLETE"
cp "$base/$prev/moments.csv" .
show tools/rar_fire_zstars.py |sed '/^check()$/,$d' >window.py
show fire_jointstars_plan_2026-12-21.md >plan.md
sha256sum *.py *.npz *.txt job.sbatch *.csv plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$host" >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq JOINT_STELLAR_VERIFIED progress.txt
sha256sum job.sbatch revision.txt host.txt policy.txt inputs.sha256 progress.txt joint.csv grids.csv >artifacts.sha256
echo JOINT_STELLAR_VERIFIED >COMPLETE
