#!/bin/bash
#SBATCH --job-name=rar-density-grow
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_growth_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_density_growth.sbatch")
out=$base/analysis/peak_density_growth_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
mode=$2
for name in peak_density_growth peak_seed_force_audit lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/peak_density_origin_1782549/summary.json" >reference.json
stage(){
    ln -s "$base/runs/$2" "$1"
    echo "$1 $2" >>sources.txt
    grep -Fxq "$3" "$1/COMPLETE"
    (cd "$1";sha256sum --strict --status -c artifacts.sha256
     if [[ -f full.sha256 ]];then sha256sum --strict --status -c full.sha256;fi)
    sha256sum "$1"/{artifacts.sha256,inputs.sha256,COMPLETE} >>inputs.sha256
}
case "$mode" in
    pilot)
        stage q peak_dual_series_1776625 DUAL_SERIES_VERIFIED
        stage n peak_dual_newton_1777551 DUAL_NEWTON_VERIFIED
        stage l peak_zoom_lepoch_1776871 LCDM_ZOOM_EARLY_VERIFIED ;;
    early)
        stage q peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
        stage n peak_dual_newton_1782256 REFERENCE_NEWTON_VERIFIED
        stage l peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED ;;
    segment)
        stage q peak_calibrated_segment_1782466 REFERENCE_DUAL_L14_SEGMENT_VERIFIED
        stage l peak_calibrated_lsegment_1782492 LCDM_REFERENCE_SEGMENT_VERIFIED ;;
    *) exit 2 ;;
esac
mkdir seed
if [[ $mode != segment ]];then
    cmp <(grep '  ic[0-9]' q/inputs.sha256) <(grep '  ic[0-9]' n/inputs.sha256)
    test "$(grep -c '  ic[0-9]' n/inputs.sha256)" -ge 35
    ln -s ../q seed/q
else
    ln -s "$base/runs/peak_dual_series_1782177" seed/q
fi
ln -s ../l seed/l
for m in seed/q seed/l;do
    (cd "$m";grep '  ic14/ic_deltab$' inputs.sha256 |sha256sum --strict --status -c -)
    sha256sum "$m/ic14/ic_deltab" >>inputs.sha256
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB peak_density_growth.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum *.py inputs.sha256 sources.txt job.sbatch revision.txt reference.json summary.json >artifacts.sha256
echo DENSITY_GROWTH_VERIFIED >COMPLETE
