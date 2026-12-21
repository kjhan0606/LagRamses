#!/bin/bash
#SBATCH --job-name=rar-mwrar
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwrar_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwrar_%j.err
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
cmp "$0" <(show tools/rar_fire_mwrar.sbatch)
out=$base/rar_fire_mwrar_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Small force and kinematic tables. No snapshots or observations. Disk allocation 64 MiB.' >policy.txt
show tools/rar_fire_mwrar.py >task.py
show fire_mwtest_rar_plan_2026-12-21.md >plan.md
export MPLCONFIGDIR="$out/.mpl" MPLBACKEND=Agg
show results/rar_fire_mwbase_1799890/curves.csv >lower.csv
show results/rar_fire_mwbase_1799890/summary.csv >lower_summary.csv
if [[ ${2:-both} == both ]];then
    d=$base/rar_fire_mwcompare_1799891
    grep -Fxq MW_COMPARISON_VERIFIED "$d/COMPLETE"
    grep -Fxq 1562489d99ee52217426c97f9b9fb493109fe504 "$d/revision.txt"
    cmp "$d/task.py" <(show tools/rar_fire_mwcompare.py)
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cp "$d/curves.csv" larger.csv
    cp "$d/summary.csv" larger_summary.csv
else
    test "$2" == lower
fi
sha256sum *.py *.csv *.txt plan.md job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MW_RAR_VERIFIED progress.txt
sha256sum job.sbatch policy.txt revision.txt progress.txt inputs.sha256 galaxies.csv rar.csv budget.csv rar.pdf rar.png >artifacts.sha256
echo MW_RAR_VERIFIED >COMPLETE
