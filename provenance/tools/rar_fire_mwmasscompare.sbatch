#!/bin/bash
#SBATCH --job-name=rar-mwmasscompare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwmasscompare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwmasscompare_%j.err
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
cmp "$0" <(show tools/rar_fire_mwmasscompare.sbatch)
out=$base/rar_fire_mwmasscompare_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Small force and kinematic tables. No snapshots or observations. Disk allocation 64 MiB.' >policy.txt
show tools/rar_fire_mwmasscompare.py >task.py
show fire_mwtest_mass_plan_2026-12-21.md >plan.md
export MPLCONFIGDIR="$out/.mpl" MPLBACKEND=Agg
show tools/rar_fire_mwproject.py >projection.py
for j in 0 1 2; do
    d="$base/rar_fire_mwmass_1800000_$j"
    grep -Fxq MW_MASS_VERIFIED "$d/COMPLETE"
    grep -Fxq 4bf7813be56320a07879a81834a6aaeed8c51362 "$d/revision.txt"
    cmp "$d/task.py" <(show tools/rar_fire_mwmass.py)
    cmp "$d/original.csv" <(show results/rar_fire_mwfield_1799867_$j/rings.csv)
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cp "$d/profiles.csv" profiles$j.csv
    cp "$d/matches.csv" matches$j.csv
done
sha256sum *.py *.csv *.txt plan.md job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MW_MASS_COMPARISON_VERIFIED progress.txt
extra=()
if [[ -f summary.csv ]]; then extra=(summary.csv radial.csv); fi
sha256sum job.sbatch policy.txt revision.txt progress.txt inputs.sha256 common.csv stellar.pdf stellar.png "${extra[@]}" >artifacts.sha256
echo MW_MASS_COMPARISON_VERIFIED >COMPLETE
