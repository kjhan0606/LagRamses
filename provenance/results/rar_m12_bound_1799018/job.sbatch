#!/bin/bash
#SBATCH --job-name=rar-m12-bound
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_bound_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_bound_%j.err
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
cmp "$0" <(show tools/rar_m12_bound.sbatch)
out=$base/rar_m12_bound_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read theoretical force profiles for a beam-convolved bound. No particle or observational velocity reads. 1 GiB disk budget.' >policy.txt
show tools/rar_m12_bound.py >task.py
d=$base/rar_m12_discs_1798997
grep -Fxq M12_DISC_GRID_VERIFIED "$d/COMPLETE"
grep -Fxq f8df371e374ef66136e16c246342aa5ed59df506 "$d/revision.txt"
cmp "$d/task.py" <(show tools/rar_m12_discs.py)
(cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$d"/{grid.csv,discs.npz} .
cp "$d/artifacts.sha256" parent.sha256
sha256sum task.py *.txt job.sbatch parent.sha256 discs.npz grid.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M12_BOUND_VERIFIED progress.txt
sha256sum task.py *.txt job.sbatch inputs.sha256 parent.sha256 limits.csv >artifacts.sha256
echo M12_BOUND_VERIFIED >COMPLETE
