#!/bin/bash
#SBATCH --job-name=rar-ic-flows
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_mask_flows_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_mask_flows_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_mask_flows.sbatch")
root=$base/analysis/peak_mask_flows_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/peak_mask_flows.py" > analysis.py
for model in l q;do
    ln -s "$base/runs/peak_pilot_l14_1775743_$model" "$model"
    mask=ic_refmap
    if [[ $model == l ]];then mask=ic_pvar_00013;fi
    grep -E "  ic14/(ic_deltab|ic_velb[xyz]|$mask)$" "$model/inputs.sha256" | sed "s|  ic14/|  $model/ic14/|" >> sources.sha256
done
test "$(wc -l < sources.sha256)" = 10
sha256sum --strict --status -c sources.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB analysis.py > summary.json
sha256sum job.sbatch analysis.py revision.txt sources.sha256 summary.json > artifacts.sha256
echo MASK_FLOW_COMPARISON_VERIFIED > COMPLETE
