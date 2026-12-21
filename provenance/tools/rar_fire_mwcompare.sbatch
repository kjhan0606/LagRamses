#!/bin/bash
#SBATCH --job-name=rar-mwcompare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwcompare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwcompare_%j.err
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
cmp "$0" <(show tools/rar_fire_mwcompare.sbatch)
out=$base/rar_fire_mwcompare_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Small force and kinematic tables. No snapshots or observations. Disk allocation 64 MiB.' >policy.txt
show tools/rar_fire_mwcompare.py >task.py
show fire_mwtest_plan_2026-12-21.md >plan.md
export MPLCONFIGDIR="$out/.mpl" MPLBACKEND=Agg
names=(m12i m12f m12m)
echo "${names[@]}" >names.txt
for i in 0 1 2;do
    p=$base/rar_fire_mwfield_1799867_$i
    h=${names[i]}
    grep -Fxq MW_FIELDS_VERIFIED "$p/COMPLETE"
    grep -Fxq "$h" "$p/host.txt"
    grep -Fxq 246bec16f5acf8ab0797ecb8073eecf4fc8b8a70 "$p/revision.txt"
    cmp "$p/task.py" <(show tools/rar_fire_mwfield.py)
    cmp "$p/job.sbatch" <(show tools/rar_fire_mwfield.sbatch)
    (cd "$p";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cp "$p/rings.csv" "$h.csv"
    cp "$p/artifacts.sha256" "$h.sha256"
done
sha256sum *.py *.txt plan.md m12?.csv m12?.sha256 job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MW_COMPARISON_VERIFIED progress.txt
sha256sum job.sbatch policy.txt names.txt revision.txt progress.txt inputs.sha256 curves.csv summary.csv features.csv curves.pdf curves.png >artifacts.sha256
echo MW_COMPARISON_VERIFIED >COMPLETE
