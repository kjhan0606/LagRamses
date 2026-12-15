#!/bin/bash
#SBATCH --job-name=rar-fft-wplot
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_window_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_window_plot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_window_plot.sbatch")
ref=$base/analysis/paired_window_1761126
(cd "$ref"; test "$(cat revision.txt)" = 5cb1f6be92c9f9c489c3a34b3bd04fbb6e536ffa
 grep -Fxq RAR_PAIRED_WINDOW_VERIFIED COMPLETE
 sha256sum --status -c inputs.sha256 artifacts.sha256 parents.sha256)
out=$base/analysis/paired_window_plot_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/paired_window_plot.py" > paired_window_plot.py
cp "$ref/"{shells,response}.csv .
sha256sum *.py *.csv > inputs.sha256
export MPLCONFIGDIR=$PWD/mpl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,matplotlib;print(sys.version,numpy.__version__,matplotlib.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -IB paired_window_plot.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt gas_window.{png,pdf} > artifacts.sha256
echo RAR_GAS_WINDOW_FIGURE_VERIFIED > COMPLETE
