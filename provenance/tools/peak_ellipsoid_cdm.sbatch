#!/bin/bash
#SBATCH --job-name=rar-ellipsoid-cdm
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_cdm_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_cdm_%j.err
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
cmp "$0" <(show tools/peak_ellipsoid_cdm.sbatch)
out=$base/analysis/peak_ellipsoid_cdm_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
mode=ellipsoid
show peak_tier_source_2026-12-21.md >plan.md
echo "Compare $mode CDM positions and velocities on the previous mask. Analysis only, no new snapshots or backups." >policy.txt
show results/peak_r2_check_1799490/summary.json >previous.json
show results/peak_r2_capacity_1799602/summary.json >cost.json
show tools/peak_ellipsoid_cdm.py >task.py
for name in peak_r2_capacity qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra lcdm_g434_trace_density lcdm_g434_displaced;do
    show tools/$name.py >"$name.py"
done
[[ $2 =~ ^[0-9]+$ ]]
ln -s "$base/initial_conditions/peak_ellipsoid_ic_$2" zoom
grep -Fxq 'TIER_VERIFIED ellipsoid' zoom/COMPLETE
grep -Fxq ef9d947397b946aaae49a30d841b0c9bcd08da64 zoom/revision.txt
grep -Fxq b5ad9feea4e263802f7f2bc92b6ea70fcef80965 zoom/music_revision.txt
cmp zoom/job.sbatch <(git -C "$repo" show "$(cat zoom/revision.txt):provenance/tools/peak_ellipsoid_ic.sbatch")
cmp zoom/task.py <(show tools/peak_ellipsoid_ic.py)
cmp zoom/design.json <(show results/peak_tier_source_1800306/summary.json)
cmp zoom/original/artifacts.sha256 <(show results/peak_tier_ic_1800013/artifacts.sha256)
(cd zoom/original; sha256sum --strict --status -c artifacts.sha256 products.sha256)
audit=$base/analysis/peak_ellipsoid_check_$3
test "$audit/zoom" -ef zoom
grep -Fxq 'TIER_COVERAGE_VERIFIED ellipsoid' "$audit/COMPLETE"
grep -Fxq e11ce2213abf5e308687d32ba7cc3ea1add25bb6 "$audit/revision.txt"
cmp "$audit/job.sbatch" <(show tools/peak_ellipsoid_check.sbatch)
cmp "$audit/task.py" <(show tools/peak_tier_check.py)
test ! -e "$audit/FAILED"
(cd "$audit";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd zoom;test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 products.sha256)
gas=$base/analysis/peak_ellipsoid_shift_1800635
test "$gas/zoom" -ef zoom
grep -Fxq "TIER_SHIFT_MEASURED ellipsoid" "$gas/COMPLETE"
cmp "$gas/artifacts.sha256" <(show results/peak_ellipsoid_shift_1800635/artifacts.sha256)
cmp "$audit/artifacts.sha256" <(show results/peak_ellipsoid_check_1800633/artifacts.sha256)
cmp zoom/artifacts.sha256 <(show results/peak_ellipsoid_ic_1800336/artifacts.sha256)
(cd "$gas";test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256)
cp "$gas/summary.json" gas.json
sha256sum job.sbatch revision.txt plan.md policy.txt gas.json *.py "$audit/artifacts.sha256" previous.json cost.json zoom/original/products.sha256 zoom/{inputs,artifacts,products}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json >artifacts.sha256
echo "TIER_CDM_MEASURED $mode" >COMPLETE
