#!/bin/bash
#SBATCH --job-name=rar-common-vol
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_common_volume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_common_volume_%j.err
set -Eeuo pipefail
module purge
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
site=$2
mode=$3
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_common_volume.sbatch")
out=$base/analysis/peak_common_volume_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$mode" > mode.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
printf '%s\n' "$site" > site.txt
for name in peak_common_volume peak_zoom_clear_radius peak_paired_shells peak_density_growth peak_seed_force_audit peak_mass_weights lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
case "$site" in
    l_PP) ic=peak_reference_zoom_1781057; ledger=peak_ledger_run_1781289; flag="REFERENCE_LEDGER_VERIFIED l" ;;
    q_PP) ic=peak_qpp_zoom_1790373; ledger=peak_qpp_first_l_1790426; flag="QPP_STEP_VERIFIED l" ;;
    *) exit 2 ;;
esac
git -C "$repo" show "$rev:provenance/results/$ic/summary.json" >target.json
git -C "$repo" show "$rev:provenance/results/$ic/products.sha256" >products.sha256
git -C "$repo" show "$rev:provenance/results/$ledger/summary.json" >first.json
git -C "$repo" show "$rev:provenance/results/$ledger/COMPLETE" | grep -Fxq "$flag"
cmp first.json "$base/runs/$ledger/summary.json"
cmp target.json "$base/initial_conditions/$ic/summary.json"
sha256sum *.py job.sbatch *.txt target.json products.sha256 first.json >inputs.sha256
stage(){
    local model=$1 folder=$2 run=$3 marker=$4 n=$5
    ln -s "$base/runs/$run" "$folder"
    grep -Fxq "$marker" "$folder/COMPLETE"
    (cd "$folder"
     sha256sum --strict --status -c artifacts.sha256
     manifest=artifacts.sha256
     if [[ -f full.sha256 ]];then
         sha256sum --strict --status -c full.sha256
         manifest=full.sha256
         grep -Fq '  full.sha256' artifacts.sha256
     fi
     grep -Fq "  output_$n/data_$n.h5" "$manifest"
     grep -Fq "  output_$n/info_$n.txt" "$manifest")
    if [[ $mode == zoom || $site == q_PP ]];then cmp target.json "$folder/site.json";fi
    if [[ $model == l || $mode == early ]];then
        digest=$(awk -v p="$model/ics/level_014/ic_deltab" '$2==p {print $1}' products.sha256)
        test "${#digest}" = 64
        grep -Fxq "$digest  ic14/ic_deltab" "$folder/inputs.sha256"
    fi
    sha256sum "$folder"/{artifacts.sha256,inputs.sha256,COMPLETE} >> inputs.sha256
    echo "$model $run" >>sources.txt
}
qindex=()
case "$site/$mode" in
    l_PP/early)
        stage q q peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED 00001
        stage l run peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED 00001 ;;
    q_PP/early)
        stage q q peak_qpp_early_q_1790529 'QPP_EARLY_VERIFIED q' 00001
        stage l run peak_qpp_early_l_1790530 'QPP_EARLY_VERIFIED l' 00001 ;;
    q_PP/zoom-split)
        source <(git -C "$repo" show "$rev:provenance/tools/peak_q49_outputs.sh")
        mode=zoom
        qindex=(7)
        stage q q "${q##*/}" "$qflag" 00007
        stage l run "${l##*/}" "$lflag" 00001 ;;
    l_PP/zoom|q_PP/zoom)
        if [[ $site == l_PP ]];then qid=1790789;lid=1790795;else qid=1790790;lid=1790796;fi
        stage q q "peak_zoom_q49_$qid" "ZOOM_Q49_VERIFIED $site" 00004
        stage l run "peak_zoom_l49_$lid" "ZOOM_L49_VERIFIED $site" 00001 ;;
    *) exit 2 ;;
esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB peak_common_volume.py "$site" "$mode" "${qindex[@]}" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum *.py inputs.sha256 sources.txt job.sbatch revision.txt products.sha256 target.json first.json mode.txt site.txt summary.json >artifacts.sha256
echo "COMMON_VOLUME_VERIFIED $site $mode" >COMPLETE
