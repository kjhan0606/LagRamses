#!/bin/bash
#SBATCH --job-name=rar-linear-epochs
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=00:40:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_linear_epochs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_linear_epochs_%j.err
set -Eeuo pipefail
module purge
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/analysis/qumond_z99_initial_1758428
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_linear_epochs.sbatch")
out=$base/analysis/peak_linear_epochs_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_linear_epochs.py" > run.py
git -C "$repo" show "$rev:provenance/results/peak_reference_ic_1781020/normalization.json" > normalization.json
git -C "$repo" show "$rev:provenance/results/peak_parent_clock_1790852/summary.json" > clock.json
git -C "$repo" show "$rev:provenance/results/peak_camb_power_1781005/binaries.sha256" > binaries.sha256
(cd "$parent";sha256sum -c --strict --status "$out/binaries.sha256")
sha256sum job.sbatch revision.txt run.py normalization.json clock.json binaries.sha256 >inputs.sha256
export RAR_TC_HMIN=1e-9 RAR_INIT_HMIN=1e-9
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE PYTHONPATH="$parent/source"
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -c 'import camb;print(camb.__file__)' |grep -Fx "$parent/source/camb/__init__.py"
"$py" -sB run.py > linear.log
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt run.py normalization.json clock.json binaries.sha256 inputs.sha256 summary.json linear.npz > artifacts.sha256
echo LINEAR_EPOCHS_VERIFIED > COMPLETE
