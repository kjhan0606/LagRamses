#!/bin/bash
#SBATCH --job-name=rar-vcheck
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vcheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vcheck_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_vcheck.sbatch")
parent=$base/analysis/rar_vwindow_1762117
cd "$parent"
grep -qx e03e57a5063a3342dce89adf7c9dd0c4a0ae755b revision.txt
grep -qx RAR_VERTICAL_ANNULI_CHECKED COMPLETE
sha256sum --status -c inputs.sha256 artifacts.sha256
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
out=$base/analysis/rar_vcheck_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/rar_vcheck.py" > rar_vcheck.py
previous=$base/analysis/rar_vprecision_1762097
(cd "$previous"; grep -qx fcaf4cd61698518d1a7f60d1b55f68a767aca548 revision.txt;grep -qx RAR_VERTICAL_PRECISION_CHECKED COMPLETE; sha256sum --status -c inputs.sha256 artifacts.sha256)
cp "$parent"/{windows.csv,bounds.csv} "$previous/precision.csv" .
cmp precision.csv "$previous/precision.csv"
for p in windows.csv bounds.csv;do cmp "$p" "$parent/$p";done
sha256sum rar_vcheck.py windows.csv bounds.csv precision.csv > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -IB rar_vcheck.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt check.csv > artifacts.sha256
echo RAR_ANNULI_PRECISION_CHECKED > COMPLETE
