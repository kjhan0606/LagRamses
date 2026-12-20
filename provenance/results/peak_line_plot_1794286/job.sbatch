#!/bin/bash
#SBATCH --job-name=rar-line-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_line_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_line_plot_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_line_plot.sbatch)
out=$base/peak_line_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
export MPLCONFIGDIR="$out/mpl"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Archived zoom profiles only. No measured velocity, new dump or backup." >policy.txt
show tools/peak_line_plot.py >peak_line_plot.py
src=results/peak_gas_los_1794235
show "$src/artifacts.sha256" >parent.sha256
for p in spectra.npz summary.json revision.txt COMPLETE;do show "$src/$p" >"parent_$p";done
grep -Fxq 'GAS_LOS_VERIFIED l_PP qnl' parent_COMPLETE
grep -Fxq db5ce64fa88cd72fb0025dc2a4c269d0a1c13b6f parent_revision.txt
grep -E '  (spectra.npz|summary.json|revision.txt)$' parent.sha256 | sed 's/  /  parent_/' >subset.sha256
test "$(wc -l <subset.sha256)" = 3
sha256sum --strict --status -c subset.sha256
ln -s parent_spectra.npz centre.npz
root=$base/peak_gas_los_1794280
(cd "$root";sha256sum --strict --status -c artifacts.sha256;grep -Fxq 'GAS_LOS_VERIFIED l_PP qnl' COMPLETE
grep -Fxq 6bb9f6f3224426bc234044eb957e29f54356ced6 revision.txt)
ln -s "$root/spectra.npz" spectra.npz
ln -s "$root/summary.json" summary.json
sha256sum *.py spectra.npz summary.json parent* job.sbatch revision.txt policy.txt subset.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_line_plot.py >report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 report.txt profiles.pdf preview.png >artifacts.sha256
echo PEAK_LINE_PLOT_VERIFIED > COMPLETE
