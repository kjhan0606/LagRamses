#!/bin/bash
#SBATCH --job-name=rar-p2-firepairplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firepairplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firepairplot_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_firepairplot.sbatch)
out=$base/rar_p2_firepairplot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Noise in projected FIRE velocity and brightness maps. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
dir=$base/rar_p2_firepairnoise_1797146
for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/rar_p2_firepairnoise_1797146/$h.sha256);done
(cd "$dir";grep -Fxq PAIR_NOISE_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$dir"/{raw.npz,calibration.csv,summary.csv} .
show results/rar_p2_fireobs_1797138/summary.csv >full.csv
export MPLCONFIGDIR=$out/mpl
show tools/rar_p2_firepairplot.py >task.py
sha256sum *.py *.npz *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq PAIR_PLOT_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt rates.csv intervals.csv pairs.pdf pairs.png >artifacts.sha256
echo PAIR_PLOT_VERIFIED >COMPLETE
