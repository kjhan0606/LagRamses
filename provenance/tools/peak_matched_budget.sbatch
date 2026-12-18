#!/bin/bash
#SBATCH --job-name=rar-force-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_matched_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_matched_budget_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
root=$base/peak_matched_budget_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_matched_budget.sbatch")
echo "$1" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$1:provenance/tools/peak_matched_budget.py" > compare.py
case $2 in
early) ids=(lcdm_components_1778969 gas_window_1778844 fixed_pc_1778776 fixed_pc_1778776) ;;
segment) ids=(lcdm_components_1779156 gas_window_1778853 fixed_pc_1779099 fixed_pc_1778797) ;;
*) exit 2 ;;
esac
dirs=(lcdm gas fixed field)
markers=(LCDM_COMPONENTS_VERIFIED "GAS_WINDOW_VERIFIED $2" FIXED_PC_VERIFIED FIXED_PC_VERIFIED)
sha256sum compare.py > inputs.sha256
for i in "${!dirs[@]}";do
    d=${dirs[i]}
    source=peak_${ids[i]}
    ln -s "$base/$source" "$d"
    if [[ $2 == early ]];then
        cmp "$d/artifacts.sha256" <(git -C "$repo" show "$1:provenance/results/$source/artifacts.sha256")
    fi
    grep -Fxq "${markers[i]}" "$d/COMPLETE"
    (cd "$d";sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,inputs.sha256,summary.json} "$d"/*.npz >> inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB compare.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt summary.json > artifacts.sha256
echo "PEAK_MATCHED_BUDGET_VERIFIED $2" > COMPLETE
