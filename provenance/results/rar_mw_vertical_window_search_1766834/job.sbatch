#!/bin/bash
#SBATCH --job-name=rar-mw-vwindows
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_mw_vertical_window_search_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_mw_vertical_window_search_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_mw_vertical_window_search.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 134217728
out=$base/analysis/rar_mw_vertical_window_search_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
for source in rar_mw_vertical_window_search rar_mw_vertical rar_isoquad; do
    git -C "$repo" show "$rev:provenance/tools/$source.py" > "$source.py"
done
sha256sum *.py job.sbatch revision.txt > inputs.sha256
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
unset PYTHONPATH LD_LIBRARY_PATH
python=/home/kjhan/miniconda3/bin/python
"$python" -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
"$python" -Bs rar_mw_vertical_window_search.py | tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 versions.txt report.txt forces.csv window_search.json > artifacts.sha256
echo RAR_MW_VERTICAL_WINDOW_SEARCH_CHECKED > COMPLETE
