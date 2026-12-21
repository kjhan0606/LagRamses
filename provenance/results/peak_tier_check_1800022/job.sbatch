#!/bin/bash
#SBATCH --job-name=rar-tier-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_check_%j.err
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
cmp "$0" <(show tools/peak_tier_check.sbatch)
out=$base/analysis/peak_tier_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
mode=$2
show peak_tier_plan_2026-12-21.md >plan.md
echo "Verify $mode masks, positions and capacities. Analysis only, no new snapshots or backups." >policy.txt
show results/peak_r2_check_1799490/summary.json >previous.json
show results/peak_r2_capacity_1799602/summary.json >cost.json
show tools/peak_tier_check.py >task.py
for name in peak_r2_capacity qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra lcdm_g434_trace_density lcdm_g434_displaced;do
    show tools/$name.py >"$name.py"
done
case "$mode" in
replay)
    ln -s "$base/initial_conditions/peak_r2_zoom_1799475" zoom
    cmp zoom/artifacts.sha256 <(show results/peak_r2_zoom_1799475/artifacts.sha256)
    grep -Fxq PAIRED_R2_L11_GENERATED zoom/COMPLETE ;;
pilot)
    ln -s "$base/initial_conditions/peak_tier_ic_1800013" zoom
    grep -Fxq 'TIER_VERIFIED pilot' zoom/COMPLETE
    grep -Fxq 2e2e803738de62e74dd3ef831ad852f4eeb446b0 zoom/revision.txt
    grep -Fxq b5ad9feea4e263802f7f2bc92b6ea70fcef80965 zoom/music_revision.txt
    cmp zoom/job.sbatch <(show tools/peak_tier_ic.sbatch)
    old=$base/analysis/peak_tier_check_$3
    grep -Fxq "TIER_COVERAGE_VERIFIED replay" "$old/COMPLETE"
    for f in *.py;do cmp "$f" "$old/$f";done
    (cd "$old"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256) ;;
*) exit 2 ;;
esac
(cd zoom;test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 products.sha256)
sha256sum job.sbatch revision.txt plan.md policy.txt *.py previous.json cost.json zoom/{inputs,artifacts,products}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json >artifacts.sha256
echo "TIER_COVERAGE_VERIFIED $mode" >COMPLETE
