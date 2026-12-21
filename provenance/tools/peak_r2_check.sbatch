#!/bin/bash
#SBATCH --job-name=rar-r2-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_check_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=${2:-compact}
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_r2_check.sbatch)
out=$base/analysis/peak_r2_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_r2_zoom_plan_2026-12-21.md >plan.md
echo "$mode GRAFIC coverage only. No evolution, snapshots or backups. 512 MiB allowance." >policy.txt
show tools/peak_r2_check.py >task.py
for name in qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra lcdm_g434_trace_density lcdm_g434_displaced;do
    show tools/$name.py >"$name.py"
done
case "$mode" in
compact)
    ln -s "$base/initial_conditions/peak_qpp_zoom_1790373" zoom
    cmp zoom/artifacts.sha256 <(show results/peak_qpp_zoom_1790373/artifacts.sha256)
    grep -Fxq PAIRED_QPP_L14_VERIFIED zoom/COMPLETE
    ;;
wide)
    [[ $3 =~ ^[0-9]+$ ]]
    replay="$base/analysis/peak_r2_check_$3"
    (cd "$replay";grep -Fxq 'R2_COVERAGE_VERIFIED compact' COMPLETE
     test ! -e FAILED
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    for src in *.py;do cmp "$src" "$replay/$src";done
    cp "$replay/artifacts.sha256" replay.sha256
    ln -s "$base/initial_conditions/peak_r2_zoom_1799475" zoom
    grep -Fxq 4763613f638d15531b23f65720bbdbc31ff04d0d zoom/revision.txt
    grep -Fxq PAIRED_R2_L11_GENERATED zoom/COMPLETE
    cmp zoom/job.sbatch <(git -C "$repo" show "$(cat zoom/revision.txt):provenance/tools/peak_r2_zoom.sbatch")
    ;;
*) exit 2;;
esac
(cd zoom;test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 products.sha256 inputs.sha256)
cmp zoom/parent/artifacts.sha256 <(show results/peak_reference_ic_1781020/artifacts.sha256)
(cd zoom/parent;sha256sum --strict --status -c artifacts.sha256)
sha256sum job.sbatch revision.txt plan.md policy.txt *.py zoom/{inputs,artifacts,products}.sha256 zoom/parent/artifacts.sha256 >inputs.sha256
if [[ $mode == wide ]];then sha256sum replay.sha256 >>inputs.sha256;fi
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json >artifacts.sha256
echo "R2_COVERAGE_VERIFIED $mode" >COMPLETE
