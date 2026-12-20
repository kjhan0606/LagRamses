#!/bin/bash
#SBATCH --job-name=rar-taylor-plot
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_taylor_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_taylor_plot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show peak_taylor_plot.sbatch)
[[ $2 =~ ^[0-9]+$ ]]
src=$base/analysis/peak_parent_taylor_$2
(cd "$src";grep -Fxq "PARENT_TAYLOR_VERIFIED $3" COMPLETE
 cmp job.sbatch <(show peak_parent_taylor.sbatch)
 cmp peak_parent_taylor.py <(show peak_parent_taylor.py)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/analysis/peak_taylor_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "Failure at $LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_taylor_plot.py > plot.py
cp "$src"/{exchange.csv,response.csv,mode.txt} .
sha256sum plot.py job.sbatch revision.txt exchange.csv response.csv mode.txt "$src"/artifacts.sha256 >inputs.sha256
export MPLCONFIGDIR=$out/mpl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 mode.txt response.png response.pdf audit.json >artifacts.sha256
echo "TAYLOR_FIGURE_VERIFIED $3" >COMPLETE
