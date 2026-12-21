#!/bin/bash
#SBATCH --job-name=rar-lpp-growth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lpp_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lpp_growth_%j.err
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
cmp "$0" <(show tools/peak_lpp_growth.sbatch)
out=$base/analysis/peak_lpp_growth_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_qpp_growth_plan_2026-12-21.md >plan.md
echo 'L14 and volume-averaged L11 fields, six existing snapshots. No new dumps or backups. 512 MiB diagnostics.' >policy.txt
show tools/peak_qpp_growth.py >task.py
for f in peak_qpp_response peak_r2_response peak_r2_gas lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units;do
    show "tools/$f.py" > "$f.py"
done
show results/peak_reference_zoom_1781057/summary.json >site.json
stage(){
    ln -s "$base/runs/$2" "$1"
    (cd "$1"
     test ! -e FAILED
     grep -Fxq "$3" COMPLETE
     echo "$4  artifacts.sha256" | sha256sum --strict --status -c -
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256
     if [[ -e full.sha256 ]];then
         sha256sum --strict --status -c full.sha256
     else
         grep -q '  output_00001/data_00001.h5$' artifacts.sha256
     fi)
}
stage q peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED 96c123cae5e49229c45b43f2b9d0486643ac1dc174290f41a7a0f918a262523d
stage n peak_dual_newton_1782256 REFERENCE_NEWTON_VERIFIED 811e89a4953f03f0a2dcd1969a63262674cf40de5c8639adb9dc76f27a85a7b1
stage l peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED b5da7d8a07c0333062430419c50a8a4280510aa7fda95f7849db9e2c69c28fc0
stage q1 peak_calibrated_segment_1789254 REFERENCE_DUAL_L14_SEGMENT_VERIFIED b709cda2090f3bdfc90e044d3c3cfa84c9ff1db5e4711777b655ea2f3d66b9b4
stage n1 peak_n160_1790673 'NEWTON_STEP160_VERIFIED l_PP' f8e0a140fcb98070da085f66e5c311920165bd0493edb76dff96d4a46a401d63
stage l1 peak_calibrated_lsegment_1782492 LCDM_REFERENCE_SEGMENT_VERIFIED 54a1d089bd7d4b7958d0ce51e87141ea024f361f8c88a82abc19e5b67b86c364
sed 's/^ use_mond=\.true\.$/ use_mond=.false./' q/effective.nml |cmp - n/effective.nml
cmp q/ramses_final3d n/ramses_final3d
grep -Fxq l_PP n1/site.txt
test q/output_00001 -ef q1/output_00001
cmp q/ramses_final3d q1/ramses_final3d
cmp q/ramses_final3d n1/ramses_final3d
test "$(grep -c '  ic[0-9]' q/inputs.sha256)" = 70
cmp <(grep '  ic[0-9]' q/inputs.sha256|sort) <(grep '  ic[0-9]' n1/inputs.sha256|sort)
for b in q n l;do
    for f in ic{8..14};do test "$b/$f/ic_deltab" -ef "${b}1/$f/ic_deltab";done
done
sha256sum job.sbatch revision.txt policy.txt plan.md site.json *.py {q,n,l,q1,n1,l1}/{artifacts,inputs}.sha256 {q,n,q1,n1}/full.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json >artifacts.sha256
echo LPP_GROWTH_MEASURED >COMPLETE
