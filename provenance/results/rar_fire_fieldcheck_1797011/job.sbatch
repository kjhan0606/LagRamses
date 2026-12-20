#!/bin/bash
#SBATCH --job-name=rar-fire-fieldcheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_fieldcheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_fieldcheck_%j.err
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
cmp "$0" <(show tools/rar_fire_fieldcheck.sbatch)
out=$base/rar_fire_fieldcheck_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Periodic force and kinematic unit checks. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_fieldcheck.py >task.py
show tools/rar_fire_nativefield.py >native.py
show tools/analyze_qumond_spherical_reference.py >reference.py
show tools/ngc2403_fr02_periodic_boxes.py >stencil.py
sha256sum *.py revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq NATIVE_SOLVER_VERIFIED progress.txt
sha256sum task.py native.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt spherical.csv >artifacts.sha256
echo NATIVE_SOLVER_VERIFIED >COMPLETE
