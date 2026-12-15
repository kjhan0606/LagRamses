#!/bin/bash
#SBATCH --job-name=rar-mode-plot
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_mode_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_mode_plot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_mode_plot.sbatch")
d=$base/analysis/paired_mode_plot_${SLURM_JOB_ID:?}
p=$base/analysis/paired_harmonics_1760189
test "$(df -B1 --output=avail "$base" |tail -1)" -gt 67108864
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$p"
 grep -Fxq HARMONICS_COMPLETE COMPLETE
 echo '4ea329cfe46e2bd6194e0b2c1d19fa99b36b47e32cf87f142a937895b773022d  artifacts.sha256' |sha256sum -c --status
 sha256sum -c --status artifacts.sha256 inputs.sha256 parents.sha256)
cp "$p"/{*.npz,amplitudes.csv,contrasts.csv,clock.json} .
extra=$base/analysis/paired_shell_check_1760239
(cd "$extra";grep -Fxq SHELL_CHECK_COMPLETE COMPLETE;sha256sum -c --status artifacts.sha256 inputs.sha256 parents.sha256)
cp "$extra"/{endpoint.csv,extended_32.npz} .
for f in paired_mode_plot paired_mode_reference;do git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py";done
sha256sum revision.txt job.sbatch *.py *.npz *.csv *.json > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1 MPLCONFIGDIR=$d/mpl
py=/home/kjhan/miniconda3/bin/python
"$py" -EB paired_mode_reference.py > replay.log
"$py" -EB paired_mode_plot.py
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 shells.csv gas_modes.pdf gas_modes.png replay.log > artifacts.sha256
echo MODE_FIGURE > COMPLETE
