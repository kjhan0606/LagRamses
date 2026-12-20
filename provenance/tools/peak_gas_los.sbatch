#!/bin/bash
#SBATCH --job-name=rar-gas-los
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=10G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_los_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_los_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
site=$2
mode=$3
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_gas_los.sbatch")
out=$base/analysis/peak_gas_los_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "failure at $LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Existing checkpoint analysis $site $mode. No simulation, dumps or backups." > policy.txt
for name in peak_gas_los peak_line_phase peak_spin_budget peak_gas_impulse ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB -c "from peak_gas_los import checks,verify;print(checks(),verify())"
stage(){
    local d=$base/runs/$2
    grep -Fxq "$3" "$d/COMPLETE"
    ln -s "$d" "$1"
    (cd "$d"; sha256sum --strict --status -c artifacts.sha256
     if test -f full.sha256;then sha256sum --strict --status -c full.sha256
     else grep -q 'output_00001/data_00001.h5$' artifacts.sha256;fi)
    local number=00001
    if [[ $1 == q1 ]];then number=00002;fi
    sha256sum "$d/output_$number"/{cooling_$number.out,info_$number.txt} >>tables.sha256
    sha256sum "$d"/{artifacts.sha256,COMPLETE,effective.nml} >>inputs.sha256
    if test -f "$d/full.sha256";then sha256sum "$d/full.sha256" >>inputs.sha256;fi
}
case $site in
    l_PP) meta=peak_reference_zoom_1781057 ;;
    q_PP) meta=peak_qpp_zoom_1790373 ;;
    *) exit 2 ;;
esac
git -C "$repo" show "$rev:provenance/results/$meta/summary.json" > site.json
sha256sum job.sbatch revision.txt site.json policy.txt *.py > inputs.sha256
case "$site-$mode" in
    l_PP-qnl) parent=1794099 ;;
    q_PP-qn) parent=1794101 ;;
    *) exit 2 ;;
esac
git -C "$repo" show "$rev:provenance/results/peak_spin_budget_$parent/summary.json" >previous.json
sha256sum previous.json >>inputs.sha256
[[ $mode == qn || $mode == qnl ]]
if [[ $site == l_PP ]];then
    stage q0 peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
    stage q1 peak_calibrated_segment_1789254 REFERENCE_DUAL_L14_SEGMENT_VERIFIED
    stage n0 peak_dual_newton_1782256 REFERENCE_NEWTON_VERIFIED
    stage n1 peak_n160_1790673 'NEWTON_STEP160_VERIFIED l_PP'
    if [[ $mode == qnl ]];then
        stage l0 peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED
        stage l1 peak_calibrated_lsegment_1782492 LCDM_REFERENCE_SEGMENT_VERIFIED
    fi
else
    stage q0 peak_qpp_early_q_1790529 'QPP_EARLY_VERIFIED q'
    stage q1 peak_qpp_segment_1790641 QPP_SEGMENT_VERIFIED
    stage n0 peak_qpp_early_n_1790597 'QPP_EARLY_VERIFIED n'
    stage n1 peak_n160_1790674 'NEWTON_STEP160_VERIFIED q_PP'
    if [[ $mode == qnl ]];then
        stage l0 peak_qpp_early_l_1790530 'QPP_EARLY_VERIFIED l'
        stage l1 peak_qpp_lsegment_1790654 QPP_LCDM_SEGMENT_VERIFIED
    fi
fi
test q1/output_00001 -ef q0/output_00001
test "$(grep -c '  ic[0-9]' q0/inputs.sha256)" = 70
for key in n0 n1;do
    cmp <(grep '  ic[0-9]' q0/inputs.sha256|sort) <(grep '  ic[0-9]' "$key/inputs.sha256"|sort)
done
for key in n0 n1 q1;do cmp "$key/ramses_final3d" q0/ramses_final3d;done
sha256sum q0/inputs.sha256 n0/inputs.sha256 n1/inputs.sha256 >>inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_gas_los.py "$site" "$mode" > report.txt
sha256sum --strict --status -c inputs.sha256 tables.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 site.json tables.sha256 summary.json spectra.npz report.txt phase.txt >artifacts.sha256
echo "GAS_LOS_VERIFIED $site $mode" > COMPLETE
