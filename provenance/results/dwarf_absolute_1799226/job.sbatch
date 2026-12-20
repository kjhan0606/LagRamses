#!/bin/bash
#SBATCH --job-name=rar-dw-shape
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_absolute_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_absolute_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/dwarf_absolute.sbatch)
out=$base/analysis/dwarf_absolute_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show dwarf_absolute_plan_2026-12-21.md >plan.md
echo 'Compare mock projected rotation speeds without rescaling. No observed speeds, snapshots or backups. 512 MiB allowance.' >policy.txt
show tools/dwarf_absolute.py >task.py
for f in trials.npz closest.csv;do
    show "results/dwarf_pressure_1799204/$f" >"$f"
    show results/dwarf_pressure_1799204/artifacts.sha256 |awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
done
sha256sum job.sbatch plan.md revision.txt policy.txt task.py trials.npz closest.csv >inputs.sha256
export MPLCONFIGDIR=$PWD/mpl
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt plan.md summary.json offsets.csv examples.csv counts.csv absolute.pdf absolute.png >artifacts.sha256
echo DWARF_ABSOLUTE_VERIFIED >COMPLETE
