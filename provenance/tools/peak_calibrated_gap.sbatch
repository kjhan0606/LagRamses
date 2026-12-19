#!/bin/bash
#SBATCH --job-name=rar-gap-cal
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_gap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_gap_%j.err
set -Eeuo pipefail
module purge
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
site=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_calibrated_gap.sbatch")
case $site in
    l_PP) first=1790688; last=1790704 ;;
    q_PP) first=1790892; last=1790705 ;;
    *) exit 2 ;;
esac
out=$base/peak_calibrated_gap_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail . | tail -1)" -gt 134217728
cp "$0" job.sbatch
echo "$rev" >revision.txt
ln -s "$base/peak_contrast_terms_$first" early
ln -s "$base/peak_contrast_terms_$last" late
ln -s "early/$site" "$site"
for name in peak_gap_history peak_density_growth peak_eint_gate peak_seed_force_audit peak_paired_shells peak_mass_weights lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
done
echo "$site $first $last" >sources.txt
sha256sum *.py revision.txt job.sbatch sources.txt >inputs.sha256
for epoch in early late;do
    (cd "$epoch"
     grep -Fxq "CONTRAST_TERMS_VERIFIED $site $epoch" COMPLETE
     expected_rev=2c09359575ac4ddfe04d3240b7f504eaa3d979ff
     if [[ $site == q_PP && $epoch == early ]];then
         expected_rev=a51c1efd879c359a05ed38de4ee79510fb4133ac
         cmp reference.json <(git -C "$repo" show "$rev:provenance/results/peak_paired_shells_1790607/summary.json")
     fi
     grep -Fxq "$expected_rev" revision.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256
     for m in q n l;do
         (cd "$site/$m";sha256sum --strict --status -c artifacts.sha256
          if [[ -f full.sha256 ]];then sha256sum --strict --status -c full.sha256
          else grep -q 'output_00001/data_00001.h5$' artifacts.sha256;fi)
     done)
    sha256sum "$epoch"/{summary.json,artifacts.sha256,inputs.sha256} >>inputs.sha256
done
cmp "early/$site/summary.json" "late/$site/summary.json"
test "early/$site/q" -ef "late/$site/initial"
test "early/$site/q/output_00001" -ef "late/$site/q/output_00001"
for m in q n l;do
    cmp "early/$site/$m/ramses_final3d" "late/$site/$m/ramses_final3d"
done
for m in n l;do
    expected=70
    if [[ $m == l ]];then expected=105;fi
    test "$(grep -c '  ic[0-9]' "early/$site/$m/inputs.sha256")" = "$expected"
    cmp <(grep '  ic[0-9]' "early/$site/$m/inputs.sha256"|sort) <(grep '  ic[0-9]' "late/$site/$m/inputs.sha256"|sort)
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB - "$site" >summary.json <<'PY'
import json, sys
from peak_gap_history import controls, calibrated
controls()
print(json.dumps(calibrated(sys.argv[1]),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.txt revision.txt job.sbatch summary.json >artifacts.sha256
echo "CALIBRATED_GAP_VERIFIED $site" >COMPLETE
