#!/bin/bash
#SBATCH --job-name=rar-mw-vvalidate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_mw_vertical_window_validate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_mw_vertical_window_validate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_mw_vertical_window_validate.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 134217728
out=$base/analysis/rar_mw_vertical_window_validate_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
for source in rar_mw_vertical_window_validate rar_mw_vertical_window_search rar_mw_vertical rar_isoquad; do
    git -C "$repo" show "$rev:provenance/tools/$source.py" > "$source.py"
done
donor=provenance/results/rar_mw_vertical_window_search_1766834
git -C "$repo" show "$rev:$donor/window_search.json" > window_search.json
git -C "$repo" show "$rev:$donor/artifacts.sha256" | awk '$2=="window_search.json"' > forecast.sha256
test "$(wc -l < forecast.sha256)" = 1
sha256sum -c --status forecast.sha256
sha256sum *.py job.sbatch revision.txt window_search.json forecast.sha256 > inputs.sha256
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
unset PYTHONPATH LD_LIBRARY_PATH
python=/home/kjhan/miniconda3/bin/python
"$python" -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
"$python" -Bs rar_mw_vertical_window_validate.py | tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 versions.txt report.txt force_validation.csv contrast_validation.csv > artifacts.sha256
echo RAR_MW_VERTICAL_WINDOW_VALIDATION_CHECKED > COMPLETE
