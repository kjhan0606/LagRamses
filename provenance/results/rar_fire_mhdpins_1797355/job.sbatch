#!/bin/bash
#SBATCH --job-name=rar-fire-mhdpins
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mhdpins_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mhdpins_%j.err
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
cmp "$0" <(show tools/rar_fire_mhdpins.sbatch)
out=$base/rar_fire_mhdpins_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_mhdpins.py >task.py
show tools/rar_fire_remote.py >remote.py
show fire_mhd_plan_2026-12-21.md >plan.md
sha256sum *.py plan.md revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_MHD_PINS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt plan.md ranges.tsv m11*.json remote.py >artifacts.sha256
echo FIRE_MHD_PINS_VERIFIED >COMPLETE
