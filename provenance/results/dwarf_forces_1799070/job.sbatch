#!/bin/bash
#SBATCH --job-name=rar-dw-forces
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_forces_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_forces_%j.err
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
cmp "$0" <(show tools/dwarf_forces.sbatch)
out=$base/analysis/dwarf_forces_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show dwarf_radial_plan_2026-12-21.md >plan.md
echo 'Measure dark particle fields. No observed velocities, dumps or backups. 512 MiB disk allowance.' >policy.txt
show tools/dwarf_forces.py >task.py
d=rar_fire_donorgas_1797763
for f in m11b.npz m11q.npz;do
    ln -s "$base/analysis/$d/$f" .
    show results/$d/inputs.sha256|awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
done
ln -s "$base/analysis/rar_fire_shell_1797148/shell.npz" .
show results/rar_fire_shell_1797148/artifacts.sha256|awk '$2=="shell.npz"'|sha256sum --strict --status -c -
show results/ddo154_fire_1798998/halo.csv >halo.csv
show results/ddo154_fire_1798998/artifacts.sha256|awk '$2=="halo.csv"'|sha256sum --strict --status -c -
sha256sum revision.txt job.sbatch policy.txt plan.md task.py *.npz halo.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch policy.txt plan.md inputs.sha256 summary.json forces.csv >artifacts.sha256
echo DWARF_FORCES_VERIFIED >COMPLETE
