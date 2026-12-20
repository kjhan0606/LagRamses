#!/bin/bash
#SBATCH --job-name=rar-short-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_plot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_short_plot.sbatch)
out=$base/peak_short_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "Read archived growth statistics only. No snapshots or backups. 1 GiB allowance." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
show tools/peak_short_plot.py >plot.py
parent=peak_short_compare_1794848
src=$base/$parent
cmp "$src/artifacts.sha256" <(show "results/$parent/artifacts.sha256")
(cd "$src";grep -Fxq PEAK_SHORT_MEASURED_paired COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
cp "$src/stats.json" .
sha256sum stats.json plot.py policy.txt revision.txt job.sbatch "$src/artifacts.sha256" >inputs.sha256
export MPLCONFIGDIR=$out/mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum plot.py policy.txt job.sbatch revision.txt inputs.sha256 growth.pdf growth.png >artifacts.sha256
echo PEAK_SHORT_FIGURE_VERIFIED >COMPLETE
