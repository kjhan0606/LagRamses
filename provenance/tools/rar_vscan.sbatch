#!/bin/bash
#SBATCH --job-name=rar-vscan
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vscan_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vscan_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_vscan.sbatch")
parent=$base/analysis/rar_surface_1761971
cd "$parent"
grep -qx 3999f90d617114be413e26ecf4312e5ccb091df6 revision.txt
grep -qx RAR_VERTICAL_SURFACE_CHECKED COMPLETE
sha256sum --status -c inputs.sha256 artifacts.sha256
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
out=$base/analysis/rar_vscan_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/rar_vscan.py" > rar_vscan.py
cp "$parent/fields.npz" .
grep '  fields.npz$' "$parent/artifacts.sha256"|sha256sum --status -c -
sha256sum rar_vscan.py fields.npz > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -IB rar_vscan.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt candidates.npz selected.csv > artifacts.sha256
echo RAR_VERTICAL_SCAN_CHECKED > COMPLETE
