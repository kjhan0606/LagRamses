#!/bin/bash
#SBATCH --job-name=rar-exterior-fig
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --no-requeue
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_exterior_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_exterior_plot_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_exterior_plot.sbatch")
out=$base/peak_exterior_plot_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_exterior_plot.py" >plot.py
for name in peak_parent_exchange_1791420 peak_parent_exterior_1791436;do
    (cd "$base/$name";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$base/$name"/{artifacts.sha256,COMPLETE} >>inputs.sha256
done
grep -Fxq 'PARENT_EXCHANGE_VERIFIED replay' "$base/peak_parent_exchange_1791420/COMPLETE"
grep -Fxq PARENT_EXTERIOR_VERIFIED "$base/peak_parent_exterior_1791436/COMPLETE"
cp "$base/peak_parent_exchange_1791420/exchange.csv" "$base/peak_parent_exterior_1791436/exterior.csv" .
sha256sum *.csv job.sbatch revision.txt plot.py >>inputs.sha256
export MPLCONFIGDIR="$PWD/mpl" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u PYTHONPATH -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt changes.json comparison.png comparison.pdf >artifacts.sha256
echo EXTERIOR_FIGURE_VERIFIED >COMPLETE
