#!/bin/bash
#SBATCH --job-name=rar-g451-rings23
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_followup_rings_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_followup_rings_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_followup_rings.sbatch")
out=$base/analysis/g451_followup_rings_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_pair_eta zoom_checkpoint_outlook g451_gas_report rar_zoom_ring_forces \
    rar_zoom_gas_rotation ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49 \
    ramses_snapshot_units zoom_tag_spin lcdm_g434_trace_density; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
py=/home/kjhan/miniconda3/bin/python
measure_pair() {
    local stage=$1 marker=$2 idx=$3 q=$4 l=$5 model dir info data
    local -a clocks=() rings=()
    for model in q l; do
        dir=$base/runs/g451_${stage}_${model}_${!model}
        info=$dir/output_$idx/info_$idx.txt
        data=$dir/output_$idx/data_$idx.h5
        (cd "$dir"
         grep -Fxq "G451_${marker}_VERIFIED $model" COMPLETE
         grep -Fxq "$idx" "output_$idx/COMPLETE"
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
         awk '$2=="rank_0.log"{print; n++} END{if(n!=1)exit 1}' logs.sha256 | sha256sum --strict --status -c -)
        sha256sum "$dir"/{artifacts.sha256,checkpoint.sha256,logs.sha256,summary.json} "$info" >>inputs.sha256
        clocks+=("$dir" "$info" "$dir/summary.json")
        rings+=("$data" "$dir/summary.json")
    done
    "$py" -sB g451_pair_eta.py "${clocks[@]}" >"$stage-forecast.json"
    "$py" -sB g451_gas_report.py "$stage-forecast.json" "$stage" "${rings[@]}" >"$stage-report.json"
}
# Prioritize the newest output. Do not republish to the first-output branch.
measure_pair extend EXTENDED 00003 1804769 1804770
measure_pair resume RESUMED 00002 1802555 1802556
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 *.py *.json >artifacts.sha256
echo G451_FOLLOWUP_RINGS_VERIFIED >COMPLETE
