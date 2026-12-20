#!/bin/bash
#SBATCH --job-name=rar-fire-xplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_crossplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_crossplot_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(show tools/rar_fire_crossplot.sbatch)
out=$base/analysis/rar_fire_crossplot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read only archived synthetic dipoles and off-source noise. No target velocity, simulations, snapshots or backups. 1 GiB disk allowance.' >policy.txt
d=$base/analysis/rar_fire_mixture_1795648
cmp "$d/artifacts.sha256" <(show results/rar_fire_mixture_1795648/artifacts.sha256)
(cd "$d";grep -Fxq J124433_MIXTURE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$d"/{summary.csv,cross.csv} .
show tools/rar_fire_crossplot.py >plot.py
sha256sum *.csv plot.py job.sbatch revision.txt policy.txt "$d/artifacts.sha256" >inputs.sha256
export MPLCONFIGDIR=$out/mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum plot.py job.sbatch inputs.sha256 revision.txt policy.txt *.csv confusion.pdf confusion.png >artifacts.sha256
echo J124433_MIXTURE_PLOT_VERIFIED >COMPLETE
