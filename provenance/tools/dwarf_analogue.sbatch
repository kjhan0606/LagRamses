#!/bin/bash
#SBATCH --job-name=rar-dw-map
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_analogue_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_analogue_%j.err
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
cmp "$0" <(show tools/dwarf_analogue.sbatch)
out=$base/analysis/dwarf_analogue_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show dwarf_analogue_plan_2026-12-21.md >plan.md
echo 'Read archived fields only. No observed speeds, simulations, snapshots or backups. 512 MiB new storage allowance.' >policy.txt
show tools/dwarf_analogue.py >task.py
get(){
    local d=$1 f=$2
    show results/$d/$f >"$f"
    show results/$d/artifacts.sha256|awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
}
for f in native.csv rings.csv swaps.csv;do get dwarf_swap_1799266 "$f";done
get dwarf_radial_1799076 profiles.csv
d=rar_fire_donorgas_1797763
show results/$d/inputs.sha256 >source.sha256
for f in core.csv m11{c,q,v}.csv; do
    ln -s "$base/analysis/$d/$f" .
    awk -v f="$f" '$2==f' source.sha256|sha256sum --strict --status -c -
done
export MPLCONFIGDIR=$PWD/plot
sha256sum job.sbatch plan.md revision.txt policy.txt task.py source.sha256 *.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch plan.md revision.txt policy.txt inputs.sha256 summary.json matches.csv effects.csv comparison.png comparison.pdf >artifacts.sha256
echo DWARF_ANALOGUE_VERIFIED >COMPLETE
