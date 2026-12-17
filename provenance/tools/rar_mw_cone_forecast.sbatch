#!/bin/bash
#SBATCH --job-name=rar-mw-cone
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_mw_cone_forecast_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_mw_cone_forecast_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_mw_cone_forecast.sbatch")
out=$base/analysis/rar_mw_cone_forecast_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
for source in rar_mw_cone_forecast rar_halo_cone rar_mw_vertical_window_search rar_mw_vertical rar_isoquad; do
    git -C "$repo" show "$rev:provenance/tools/$source.py" > "$source.py"
done
donor=provenance/results/rar_mw_vertical_window_validate_1766839
git -C "$repo" show "$rev:$donor/force_validation.csv" > force_validation.csv
git -C "$repo" show "$rev:$donor/artifacts.sha256" | awk '$2=="force_validation.csv"' > forecast.sha256
test "$(wc -l < forecast.sha256)" = 1
sha256sum -c --status forecast.sha256
printf '%s\n' 'Compute only existing 18 Galactic baryon models and nominal published spatial footprints with reflected aperture kernels. No observational acceleration or velocity values, simulation snapshots, or backups.' > output_policy.txt
sha256sum *.py job.sbatch revision.txt force_validation.csv forecast.sha256 output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs rar_mw_cone_forecast.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 summary.json force_components.csv witnesses.csv report.txt > artifacts.sha256
echo RAR_MW_CONE_FORECAST_CHECKED > COMPLETE
