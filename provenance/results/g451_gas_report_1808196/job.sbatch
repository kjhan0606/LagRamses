#!/bin/bash
#SBATCH --job-name=rar-g451-gas-report
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_gas_report_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_gas_report_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH LD_LIBRARY_PATH PYTHONHOME PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
sample=${2:?control or epoch}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_gas_report.sbatch")
out=$base/analysis/g451_gas_report_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
for f in g451_gas_report rar_zoom_ring_forces rar_zoom_gas_rotation ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49 ramses_snapshot_units zoom_tag_spin lcdm_g434_trace_density;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
case "$sample" in
control) eta=1807253; q=peak_qpp_p3_z84_q_1793478; l=peak_qpp_p3_z84_l_1793479; idx=00002 ;;
epoch) eta=1807256; q=g451_epoch_q_1801899; l=g451_epoch_l_1801900; idx=00001 ;;
*) exit 2 ;;
esac
timing=$base/analysis/g451_pair_eta_$eta
(cd "$timing";grep -Fxq "$sample PAIRED_ETA_VERIFIED" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
args=()
for model in q l; do
    dir=$base/runs/${!model}
    data="output_$idx/data_$idx.h5"
    summary=$dir/summary.json
    test -s "$dir/output_$idx/COMPLETE"
    if [[ $sample == control ]];then
        summary=$base/analysis/zoom_epoch_control_1801898/$model.json
        grep -Fxq "QPP_P3_Z84_VERIFIED $model" "$dir/COMPLETE"
    else
        (cd "$dir";grep -Fxq "G451_EPOCH_VERIFIED $model" COMPLETE
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    fi
    args+=("$dir/$data" "$summary")
done
/home/kjhan/miniconda3/bin/python -sB g451_gas_report.py "$timing/forecast.json" "$sample" "${args[@]}" >report.json
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum *.py revision.txt job.sbatch report.json >artifacts.sha256
echo "$sample G451_GAS_REPORT_VERIFIED" >COMPLETE
# Publish just the compact science report for the remote notification reader.
ref=refs/heads/codex/g451-first-output
if [[ $sample == control ]];then
    printf '%s\n' '{"sample":"waiting_for_g451_first_common_snapshot"}' >public.json
    parents=()
else
    cp report.json public.json
    parent=$(git -C "$repo" ls-remote --exit-code origin "$ref" | cut -f1)
    git -C "$repo" show "$parent:status.json" |grep -Fxq '{"sample":"waiting_for_g451_first_common_snapshot"}'
    parents=(-p "$parent")
fi
blob=$(git -C "$repo" hash-object -w "$out/public.json")
tree=$(printf '100644 blob %s\tstatus.json\n' "$blob" |git -C "$repo" mktree)
commit=$(git -C "$repo" commit-tree "$tree" "${parents[@]}" -m "G451 first common output status ($sample)")
git -C "$repo" push origin "$commit:$ref"
echo "$commit" >published.txt
