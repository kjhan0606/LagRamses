#!/bin/bash
#SBATCH --job-name=rar-qz99-window
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_z99_window_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_z99_window_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_z99_window.sbatch")
out=$base/analysis/qumond_z99_window_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
arch=provenance/results/qumond_z99_initial_1758428
mkdir parent
git -C "$repo" archive "$rev:$arch" |tar xf - -C parent
(cd parent;sha256sum --status -c local.sha256)
for p in probe.py fine coarse_fixed fine_tighter;do ln -s "parent/$p" .;done
git -C "$repo" show "$rev:provenance/tools/qumond_z99_window.py" > qumond_z99_window.py
sha256sum job.sbatch revision.txt parent/local.sha256 probe.py qumond_z99_window.py {fine,coarse_fixed,fine_tighter}/samples.npz > inputs.sha256
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -Bs qumond_z99_window.py |tee report.txt
sha256sum --status -c inputs.sha256
(cd parent;sha256sum --status -c local.sha256)
sha256sum inputs.sha256 report.txt windows.csv > artifacts.sha256
echo QUMOND_Z99_WINDOW_MEASURED > COMPLETE
