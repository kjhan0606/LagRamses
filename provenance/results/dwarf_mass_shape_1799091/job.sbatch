#!/bin/bash
#SBATCH --job-name=rar-dw-mass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_mass_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_mass_shape_%j.err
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
cmp "$0" <(show tools/dwarf_mass_shape.sbatch)
out=$base/analysis/dwarf_mass_shape_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show dwarf_radial_plan_2026-12-21.md >plan.md
echo 'Fit analytic alternatives to theoretical circular speeds. No observed velocities or new simulation output. 512 MiB allowance.' >policy.txt
show tools/dwarf_mass_shape.py >task.py
d=dwarf_radial_1799076
for f in profiles.csv trials.csv;do
    show results/$d/$f >"$f"
    show results/$d/artifacts.sha256 |awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
done
d=dwarf_core_shape_1799084
for f in anchors.csv model.csv;do
    show results/$d/$f >"$f"
    show results/$d/artifacts.sha256 |awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
done
for k in m11b m11q;do
    d=rar_fire_profile_1795258
    if [[ $k == m11q ]];then d=rar_fire_qmass_1795685;fi
    show results/$d/host.json >"$k.json"
    show results/$d/artifacts.sha256 |awk -v k="$k" '$2=="host.json"{print $1"  "k".json"}'|sha256sum --strict --status -c -
done
export MPLCONFIGDIR="$out/mpl"
sha256sum job.sbatch revision.txt plan.md task.py policy.txt m11*.json *.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 checks.csv predictions.csv summary.json shape.png shape.pdf >artifacts.sha256
echo DWARF_MASS_SHAPE_VERIFIED >COMPLETE
