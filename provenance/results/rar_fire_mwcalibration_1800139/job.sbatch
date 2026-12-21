#!/bin/bash
#SBATCH --job-name=rar-mwcalibration
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwcalibration_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwcalibration_%j.err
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
cmp "$0" <(show tools/rar_fire_mwcalibration.sbatch)
out=$base/rar_fire_mwcalibration_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Small force and kinematic tables. No snapshots or observations. Disk allocation 64 MiB.' >policy.txt
show tools/rar_fire_mwcalibration.py >task.py
show fire_mwtest_calibration_plan_2026-12-21.md >plan.md
export MPLCONFIGDIR="$out/.mpl" MPLBACKEND=Agg
show results/rar_fire_mwshape_1800130/views.csv >views.csv
show results/rar_fire_mwshape_1800130/artifacts.sha256 |grep ' views.csv$' |sha256sum --strict --status -c -
for j in 0 1 2; do
    d="$base/rar_fire_mwsky_1800050_$j"
    grep -Fxq MW_SKY_VERIFIED "$d/COMPLETE"
    grep -Fxq 52c1051c1384f438b173f9594f5d6b6058df151d "$d/revision.txt"
    cmp "$d/task.py" <(show tools/rar_fire_mwsky.py)
    cmp "$d/original.csv" <(show results/rar_fire_mwfield_1799867_$j/rings.csv)
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cp "$d/sky.csv" sky$j.csv
    if [[ -f "$d/recovered.csv" ]]; then cp "$d/recovered.csv" recovered$j.csv; fi
done
sha256sum *.py *.csv *.txt plan.md job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MW_CALIBRATION_VERIFIED progress.txt
sha256sum job.sbatch policy.txt revision.txt progress.txt inputs.sha256 tolerances.csv counts.csv >artifacts.sha256
echo MW_CALIBRATION_VERIFIED >COMPLETE
