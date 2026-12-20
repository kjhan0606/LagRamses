#!/bin/bash
#SBATCH --job-name=rar-fire-amrcompare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_amrcompare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_amrcompare_%j.err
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
cmp "$0" <(show tools/rar_fire_amrcompare.sbatch)
out=$base/rar_fire_amrcompare_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_amrcompare.py >task.py
for id in 1797260 1797261;do
    level=$(show results/rar_fire_composite_$id/level.txt)
    [[ $level =~ ^[89]$ ]]
    show results/rar_fire_composite_$id/measure.csv >measure$level.csv
    show results/rar_fire_composite_$id/progress.txt >progress$level.txt
done
show results/rar_fire_equalforce_1797217/curves.csv >curves.csv
sha256sum *.py *.csv progress?.txt revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_COMPOSITE_CHECKED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt stats.csv contrast.csv matching.csv >artifacts.sha256
echo FIRE_COMPOSITE_CHECKED >COMPLETE
