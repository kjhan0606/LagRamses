#!/bin/bash
#SBATCH --job-name=rar-g434-align
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_align_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_align_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_align.sbatch)
d=$base/analysis/g434_align_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read three matched Group 434 snapshots at z=65.58. No evolution, dumps or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
prior=$base/analysis/g434_resolve_1793790
(cd "$prior"
 grep -Fxq G434_FIXED_FIELDS_MEASURED COMPLETE
 cmp artifacts.sha256 <(show results/g434_resolve_1793790/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$prior"/{thermal.json,fields.json} .
show results/g434_growth_modes_1775005/positions.tsv >positions.tsv
l=$base/runs/g434_work_match_L461JoC1
q=$base/runs/qumond_g434_sources_1765639
b=$base/runs/qumond_g434_sources_1774968
cmp "$l/checkpoint.sha256" <(show results/g434_work_match_1793781/checkpoint.sha256)
grep -Fxq G434_WORK_MATCHED_THERMAL_CHECKS "$l/COMPLETE"
grep -Fxq matched_thermal_checks_passed "$l/thermal.txt"
test ! -e "$l/HOLD" && test ! -e "$l/FAILED" || exit 1
echo "$l/trial/output_00001/data_00001.h5" >lcdm.txt
echo "$q/output_00005/data_00005.h5" >mond.txt
echo "$b/output_00003/data_00003.h5" >newton.txt
ln -s "$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap" mask
echo 'f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37  mask' >inputs.sha256
grep -F "$b/" <(show results/g434_response_1793004/inputs.sha256) >>inputs.sha256
echo 'efebc6cd075dbb09fe5bdd2131716fed3ad09944dd510347c6f574ac6f4fb4a8  '"$(cat lcdm.txt)" >sources.sha256
echo '09d5c4d099aef63ef7c408f7e43adb5a8ad17491ca96f5dcf4202f80defddff0  '"$(cat mond.txt)" >>sources.sha256
echo '889f71a55937908a73242249782e59ba15cad63c88d7376f397bd6d8df12ef07  '"$(cat newton.txt)" >>sources.sha256
git -C "$repo" archive "$rev" -- provenance/tools/{g434_align,g434_resolve,g434_matched_thermal,qumond_remap_fft,qumond_remap_source,paired_composite,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py |tar xf -
sha256sum *.txt *.json job.sbatch positions.tsv sources.sha256 provenance/tools/*.py "$prior/artifacts.sha256" "$l/checkpoint.sha256" "$q/checkpoint.sha256" >>inputs.sha256
sha256sum --strict --status -c inputs.sha256 sources.sha256
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_align.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.sha256 job.sbatch revision.txt policy.txt summary.csv windows.csv >artifacts.sha256
echo G434_MATCHED_VECTOR_COMPARISON > COMPLETE
