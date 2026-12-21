#!/bin/bash
#SBATCH --job-name=rar-zface
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=18G
#SBATCH --time=00:20:00
#SBATCH --array=0-2%2
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_zoom_face_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_zoom_face_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_zoom_face.sbatch)
out=$base/analysis/rar_zoom_face_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read only two archived outputs per model. No simulation, snapshot or backup. 64 MiB per task.' >policy.txt
show tools/rar_zoom_face.py >task.py
show rar_zoom_face_plan_2026-12-21.md >plan.md
for p in ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do show tools/$p.py >$p.py;done
sourceid=1778206
case "$SLURM_ARRAY_TASK_ID" in
    0) tag=q; left=peak_cut13_series_1778153; right=peak_dual_series_1776625 ;;
    1) tag=n; left=peak_cut13_series_1778154; right=peak_dual_newton_1777551 ;;
    2) tag=l; left=peak_cut13_lcdm_1778200; right=peak_zoom_lepoch_1776871;sourceid=1778205 ;;
esac
ln -s "$base/runs/$left" "${tag}13"
ln -s "$base/runs/$right" "${tag}14"
echo "$tag $left $right" >sources.txt
show results/peak_cut13_filter_$sourceid/summary.json >central.json
show results/peak_cut13_filter_$sourceid/inputs.sha256 |grep "  ${tag}1[34]/" >parents.sha256
sha256sum --strict --status -c parents.sha256
for d in "${tag}13" "${tag}14";do
    test -f "$d/COMPLETE"; test ! -e "$d/FAILED"
    manifest=full.sha256
    if [[ $tag == l ]];then manifest=artifacts.sha256;fi
    grep -E "  output_00001/data_00001.h5$" "$d/$manifest" | sed "s@  output@  $d/output@" >>snapshots.sha256
done
test "$(wc -l <snapshots.sha256)" = 2
sha256sum --strict --status -c snapshots.sha256
for lev in {8..13};do test "$(realpath "${tag}13/ic$lev")" = "$(realpath "${tag}14/ic$lev")";done
cmp "${tag}13/ramses_final3d" "${tag}14/ramses_final3d"
sha256sum *.py *.txt plan.md central.json parents.sha256 snapshots.sha256 job.sbatch ${tag}1[34]/output_00001/info_00001.txt >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
/home/kjhan/miniconda3/bin/python -IsB task.py "$tag" >progress.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
grep -Fxq ZOOM_FACES_VERIFIED progress.txt
sha256sum *.txt job.sbatch inputs.sha256 snapshots.sha256 parents.sha256 grid.json faces.csv >artifacts.sha256
echo ZOOM_FACES_VERIFIED >COMPLETE
