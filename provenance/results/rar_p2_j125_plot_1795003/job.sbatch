#!/bin/bash
#SBATCH --job-name=rar-p2-j125-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j125_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j125_plot_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_j125_plot.sbatch)
out=$base/rar_p2_j125_plot_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo "Imaging cross-validation tables only. No rotation data, snapshots or backups." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/rar_p2_j125_plot.py >plot.py
src=results/rar_p2_j125_cv_1794979
for f in summary.csv cross.csv pairs.csv; do
    show "$src/$f" >"$f"
    show "$src/artifacts.sha256" |grep -F "  $f" >>inputs.sha256
done
sha256sum --strict --status -c inputs.sha256
export MPLCONFIGDIR=$out/mpl
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum job.sbatch revision.txt policy.txt plot.py inputs.sha256 best.csv smoothing.pdf smoothing.png >artifacts.sha256
echo J125956_SMOOTHING_FIGURE >COMPLETE
