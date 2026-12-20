#!/bin/bash
#SBATCH --job-name=rar-fire-donors
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_donors_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_donors_%j.err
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
cmp "$0" <(show tools/rar_fire_donors.sbatch)
out=$base/rar_fire_donors_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Existing static FIRE fields. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_donors.py >task.py
show results/rar_p2_firepopulation_1797459/radii.csv >radii.csv
show results/rar_fire_extended_1797098/extended.csv >core.csv
show results/rar_p2_fireqfield_1797205/fields.csv >m11q.csv
show results/rar_fire_mhdfield_1797369_1/fields.csv >m11c.csv
show results/rar_fire_mhdfield_1797369_2/fields.csv >m11v.csv
for t in core m11q m11c m11v radii;do cmp "$t.csv" "$base/rar_p2_fireedge_1797495/$t.csv";done
sha256sum *.py *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_DONORS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt results.csv methods.csv summary.csv curves.csv shuffles.csv donors.csv >artifacts.sha256
echo FIRE_DONORS_VERIFIED >COMPLETE
