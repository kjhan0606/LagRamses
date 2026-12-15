#!/bin/bash
#SBATCH --job-name=rar-fft-forecast
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_forecast_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_forecast_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_forecast.sbatch")
out=$base/analysis/paired_forecast_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
for f in paired_harmonics paired_forecast;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
git -C "$repo" show "$rev:tests/qumond_parent_force.py" > qumond_parent_force.py
for f in paired_mode_reference.py extended_64.npz;do
    git -C "$repo" show "$rev:provenance/results/paired_shell_1760240/replay/$f" > "$f"
done
sha256sum --status -c - <<'SUMS'
ad8b5df74c6c795e4444eff975ec85a2dcc4bb20803d0ed40280586ff0e5b2e1  extended_64.npz
8e43841995c9b8049925ffff7b12d6fa8141bdac2e0d326dea9e8fff6a5303aa  paired_mode_reference.py
910a06e7ffc72b7ca16048d33ca155d605bb217a2022733704dd8f4ed99a15b1  qumond_parent_force.py
SUMS
sha256sum *.py extended_64.npz > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -Bs paired_forecast.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt forecast.npz forecast.csv > artifacts.sha256
echo RAR_FORECAST_VERIFIED > COMPLETE
