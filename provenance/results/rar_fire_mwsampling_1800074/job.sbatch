#!/bin/bash
#SBATCH --job-name=rar-mwsampling
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwsampling_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwsampling_%j.err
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
cmp "$0" <(show tools/rar_fire_mwsampling.sbatch)
out=$base/rar_fire_mwsampling_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Small force and kinematic tables. No snapshots or observations. Disk allocation 64 MiB.' >policy.txt
show tools/rar_fire_mwsampling.py >task.py
show fire_mwtest_sparc_plan_2026-12-21.md >plan.md
for j in 0 1 2;do
    d=rar_fire_mwfield_1799867_$j
    show results/$d/rings.csv >ref$j.csv
    show results/$d/artifacts.sha256 | grep ' rings.csv$' | sed "s/rings.csv$/ref$j.csv/" | sha256sum --strict --status -c -
done
p=rar_fire_mwsparc_1800070
for file in fits.csv coverage.csv; do
    show results/$p/$file >"$file"
    show results/$p/artifacts.sha256 | grep " $file$" | sha256sum --strict --status -c -
done
show results/sparc_cross_pairs_1755516/parents.sha256 >parents.sha256
sha256sum --strict --status -c parents.sha256
sha256sum *.py *.csv *.txt plan.md job.sbatch parents.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py /home/kjhan/BackUP/rar >progress.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
grep -Fxq MW_SAMPLING_VERIFIED progress.txt
sha256sum job.sbatch policy.txt revision.txt progress.txt inputs.sha256 parents.sha256 limits.csv sampling.csv >artifacts.sha256
echo MW_SAMPLING_VERIFIED >COMPLETE
