#!/bin/bash
#SBATCH --job-name=rar-vplot
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vplot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_vplot.sbatch")
parent=$base/analysis/rar_vheight_1761021
test "$(cat "$parent/revision.txt")" = 30006e6ba34a8cbaf1310502602a6ee5b408fd8d
grep -Fxq RAR_VERTICAL_HEIGHT_CHECKED "$parent/COMPLETE"
test ! -e "$parent/FAILED"
(cd "$parent";sha256sum --status -c inputs.sha256 artifacts.sha256)
out=$base/analysis/rar_vplot_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/rar_vplot.py" > rar_vplot.py
cp "$parent"/{profiles.json,bounds.csv} .
cmp profiles.json "$parent/profiles.json"
cmp bounds.csv "$parent/bounds.csv"
sha256sum profiles.json bounds.csv rar_vplot.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR=$PWD/mpl
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,matplotlib;print(sys.version,numpy.__version__,matplotlib.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -IB rar_vplot.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt vertical_order.{png,pdf} recheck.csv heights.csv kuzmin.csv > artifacts.sha256
echo RAR_VERTICAL_PLOT_CHECKED > COMPLETE
