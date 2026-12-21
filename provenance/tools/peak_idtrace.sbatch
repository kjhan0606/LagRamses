#!/bin/bash
#SBATCH --job-name=rar-idtrace
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_idtrace_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_idtrace_%j.err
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
cmp "$0" <(show tools/peak_idtrace.sbatch)
out=$base/analysis/peak_idtrace_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
mode=$2
echo "Read CDM IDs for $mode only. No simulations, snapshots or backups. Budget 512 MiB." >policy.txt
show peak_idtrace_plan_2026-12-21.md >plan.md
show tools/peak_idtrace.py >task.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
show results/peak_r2_check_1799490/summary.json >coverage.json
ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_idmap_tEkUg3xX start
ln -s "$base/initial_conditions/peak_r2_zoom_1799475" zoom
cmp start/artifacts.sha256 <(show results/peak_idmap_1799894/artifacts.sha256)
cmp zoom/artifacts.sha256 <(show results/peak_r2_zoom_1799475/artifacts.sha256)
(cd start;test ! -e FAILED;grep -Fxq INITIAL_CDM_WRITTEN COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
(cd zoom;test ! -e FAILED;grep -Fxq PAIRED_R2_L11_GENERATED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 products.sha256)
sha256sum job.sbatch revision.txt plan.md policy.txt *.py coverage.json start/{inputs,artifacts,full}.sha256 zoom/{artifacts,products}.sha256 >inputs.sha256
case "$mode" in
 initial) marker=IDTRACE_INITIAL ;;
 test)
    marker=IDTRACE_DIAGNOSTIC_ONLY
    ln -s "$base/runs/peak_parent_z9_1795166" end
    test -e end/FAILED;test ! -e end/COMPLETE
    (cd end;show results/peak_l9_log_1798804/inputs.sha256 |grep '  output_00001/data_00001.h5$' |sha256sum --strict --status -c -)
    ;;
 parent)
    marker=IDTRACE_PARENT
    show tools/peak_z9_pair.sh >pair.sh
    bash pair.sh "$repo" "$base"
    ln -s l end
    cmp start/ramses_final3d end/ramses_final3d
    sha256sum pair.sh l/artifacts.sha256 q/artifacts.sha256 >>inputs.sha256
    ;;
 *) exit 1;;
esac
if [[ $mode != initial ]];then
    show "results/peak_idtrace_$3/summary.json" >initial.json
    show "results/peak_idtrace_$3/COMPLETE"|grep -Fxq IDTRACE_INITIAL
    cmp <(grep '  ic8/ic_' end/inputs.sha256|sort) <(grep '  ic8/ic_' start/inputs.sha256|sort)
    sha256sum initial.json end/inputs.sha256 >>inputs.sha256
fi
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json >artifacts.sha256
if [[ $mode != initial ]];then sha256sum origins.csv >>artifacts.sha256;fi
echo "$marker" >COMPLETE
