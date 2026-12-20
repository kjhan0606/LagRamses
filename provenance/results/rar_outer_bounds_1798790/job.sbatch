#!/bin/bash
#SBATCH --job-name=rar-out-bounds
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_bounds_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_bounds_%j.err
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
cmp "$0" <(show tools/rar_outer_bounds.sbatch)
out=$base/rar_outer_bounds_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Solve common mass bounds with archived baryonic accelerations. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_outer_bounds.py >task.py
export MPLCONFIGDIR="$out/.mpl"
for pair in mh:rar_outer_mass_1798742 wa:rar_outer_walls_1798776;do
    for f in scans profiles;do show results/${pair#*:}/$f.csv >"${pair%:*}_$f.csv";done
done
sha256sum *.py *.txt job.sbatch *.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MASS_LIMITS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt limits.csv feasible.csv limits.png limits.pdf >artifacts.sha256
echo MASS_LIMITS_VERIFIED >COMPLETE
