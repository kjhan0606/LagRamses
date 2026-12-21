#!/bin/bash
#SBATCH --job-name=rar-growth-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_growth_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_growth_plot_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_growth_plot.sbatch)
out=$base/analysis/peak_growth_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Early gas velocities, two locations, no evolution, snapshots or backups. 512 MiB allowance.' >policy.txt
export MPLCONFIGDIR="$out/mpl"
show tools/peak_growth_plot.py >task.py
show peak_qpp_growth_plan_2026-12-21.md >plan.md
for s in q l;do
    if [[ $s == q ]];then id=1799836;else id=1799847;fi
    d=results/peak_${s}pp_growth_$id
    show "$d/COMPLETE" | grep -Fxq "${s^^}PP_GROWTH_MEASURED"
    show "$d/summary.json" >"$s.json"
    test "$(sha256sum "$s.json"|cut -d' ' -f1)" = "$(show "$d/artifacts.sha256"|awk '$2=="summary.json"{print $1}')"
done
sha256sum job.sbatch revision.txt policy.txt plan.md task.py q.json l.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json response.pdf response.png >artifacts.sha256
echo GROWTH_PLOT_VERIFIED >COMPLETE
