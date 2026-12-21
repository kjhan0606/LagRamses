#!/bin/bash
#SBATCH --job-name=rar-peak-path3
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=10G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_path_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_path_check_%j.err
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
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_path_check.sbatch")
out=$base/analysis/peak_path_check_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "failure at $LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Existing checkpoint analysis $site $mode. No simulation, dumps or backups." > policy.txt
for name in peak_path_check peak_path peak_gas_impulse ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
stage(){
    local d=$base/runs/$2
    grep -Fxq "$3" "$d/COMPLETE"
    ln -s "$d" "$1"
    (cd "$d"; sha256sum --strict --status -c artifacts.sha256
     if test -f full.sha256;then sha256sum --strict --status -c full.sha256
     else grep -q 'output_00001/data_00001.h5$' artifacts.sha256;fi)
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
case "$site" in
    l_PP) prior=1795964 ;;
    q_PP) prior=1795965 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/results/peak_path_$prior/$1"; }
show prior.json >prior.json
show volume.csv >prior.csv
cmp site.json <(show site.json)
sha256sum prior.json prior.csv >>inputs.sha256
case "$site-$mode" in
    l_PP-n)
        stage n0 peak_dual_newton_1782256 REFERENCE_NEWTON_VERIFIED
        stage n1 peak_n160_1790673 'NEWTON_STEP160_VERIFIED l_PP'
        stage n2 peak_n320_12Wx2VMm 'NEWTON_STEP320_VERIFIED l_PP' ;;
    q_PP-n)
        stage n0 peak_qpp_early_n_1790597 'QPP_EARLY_VERIFIED n'
        stage n1 peak_n160_1790674 'NEWTON_STEP160_VERIFIED q_PP'
        stage n2 peak_n320_Hw7fIEZA 'NEWTON_STEP320_VERIFIED q_PP' ;;
    l_PP-ql)
        stage q0 peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
        stage q1 peak_calibrated_segment_1789254 REFERENCE_DUAL_L14_SEGMENT_VERIFIED
        git -C "$repo" show "$rev:provenance/tools/peak_q320_stage.sh" >peak_q320_stage.sh
        source ./peak_q320_stage.sh "${4:-1789313}" "${5:-1789434}" ql
        stage q2 "$route_dir" Q320_VERIFIED
        stage l0 peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED
        stage l1 peak_calibrated_lsegment_1782492 LCDM_REFERENCE_SEGMENT_VERIFIED
        stage l2 "$route_l_dir" LCDM_REFERENCE_SEGMENT_VERIFIED ;;
    q_PP-ql)
        stage q0 peak_qpp_early_q_1790529 'QPP_EARLY_VERIFIED q'
        stage q1 peak_qpp_segment_1790641 QPP_SEGMENT_VERIFIED
        source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_320_source.sh") "${4:-original}" ql
        stage q2 "$q_run" QPP_320_VERIFIED
        stage l0 peak_qpp_early_l_1790530 'QPP_EARLY_VERIFIED l'
        stage l1 peak_qpp_lsegment_1790654 QPP_LCDM_SEGMENT_VERIFIED
        stage l2 "$l_run" QPP_LCDM_320_VERIFIED ;;
    *) exit 2 ;;
esac
if [[ $mode == n ]];then
    test n2/output_00001 -ef n1/output_00001
    cmp n0/ramses_final3d n1/ramses_final3d
    cmp n1/ramses_final3d n2/ramses_final3d
else
    if [[ $site == q_PP ]];then test q2/output_00002 -ef q1/output_00002;fi
    test q1/output_00001 -ef q0/output_00001
    cmp q0/ramses_final3d q1/ramses_final3d
    cmp q1/ramses_final3d q2/ramses_final3d
    cmp l1/ramses_final3d l2/ramses_final3d
    cmp l1/ic14/ic_deltab l2/ic14/ic_deltab
fi
if [[ -f qpp_route.sha256 ]]; then sha256sum --strict --status -c qpp_route.sha256; sha256sum qpp_route.sha256 >>inputs.sha256; fi
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB peak_path_check.py "$site" "$mode"
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 *.py site.json prior.json prior.csv summary.json check.csv >artifacts.sha256
echo "GAS_PATH_THREE_EPOCHS_VERIFIED $site $mode" > COMPLETE
