#!/bin/bash
#SBATCH --job-name=rar-fire-probe
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_probe_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_probe_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_fire_probe.sbatch)
out=$base/rar_fire_probe_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "FIRE-2 Core probe. Public data only. No target velocities, no new snapshots or backups. 1 GiB disk allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/rar_fire_remote.py >remote.py
show tools/rar_fire_probe.py >task.py
py=/home/kjhan/miniconda3/bin/python
sha256sum *.py policy.txt revision.txt job.sbatch >inputs.sha256
env -u LD_LIBRARY_PATH "$py" -IsB task.py >catalog.txt
test "$(grep -c '^done' catalog.txt)" = 10
sha256sum --strict --status -c inputs.sha256
sha256sum *.py policy.txt revision.txt job.sbatch inputs.sha256 ranges.tsv catalog.txt >artifacts.sha256
echo FIRE_CORE_METADATA_VERIFIED >COMPLETE
