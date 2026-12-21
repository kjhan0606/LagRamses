#!/bin/bash
#SBATCH --job-name=rar-mwpin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwpin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwpin_%j.err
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
cmp "$0" <(show tools/rar_fire_mwpin.sbatch)
out=$base/rar_fire_mwpin_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Public FIRE-2 snapshot 600 metadata. No new snapshots, observed velocities or backups. 1 GiB disk budget per host.' >policy.txt
show tools/rar_fire_mwpin.py >task.py
show tools/rar_fire_remote.py >remote.py
show fire_mwtest_plan_2026-12-21.md >plan.md
sha256sum *.py *.txt plan.md job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MW_PINS_VERIFIED progress.txt
sha256sum *.txt job.sbatch inputs.sha256 ranges.tsv m12?.json >artifacts.sha256
echo MW_PINS_VERIFIED >COMPLETE
