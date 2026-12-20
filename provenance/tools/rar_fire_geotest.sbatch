#!/bin/bash
#SBATCH --job-name=rar-fire-geotest
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_geotest_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_geotest_%j.err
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
cmp "$0" <(show tools/rar_fire_geotest.sbatch)
out=$base/rar_fire_geotest_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_geotest.py >task.py
show results/rar_fire_geometry_1797185/geometry.csv >g16.csv
show results/rar_fire_geometry_1797186/geometry.csv >g40.csv
show results/rar_fire_outer_1797157/forces.csv >forces.csv
show results/rar_fire_edge_1797176/intrinsic.csv >intrinsic.csv
sha256sum *.py *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_SHAPE_CHECKED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt summary.csv ratios.csv profiles.csv >artifacts.sha256
echo FIRE_SHAPE_CHECKED >COMPLETE
