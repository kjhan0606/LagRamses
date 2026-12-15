#!/bin/bash
#SBATCH --job-name=rar-core-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_core_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_core_plot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_core_plot.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
out=$base/analysis/rar_core_plot_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Existing ring tables only. No simulations, snapshots, backups, or new velocities." > policy.txt
src=$base/analysis/rar_core_time_1759945
(cd "$src"; grep -Fxq CORE_TIME_CHECKED COMPLETE
 echo '472ed99feadc482bcc0568471987a57a87ee454f1f758e4d0c653133721b7121  artifacts.sha256'|sha256sum -c --status
 sha256sum -c --status artifacts.sha256 inputs.sha256)
cp "$src"/{rings.json,photometry.txt,rar_halo_core.py,rar_core_time.py,durations.csv} .
git -C "$repo" show "$rev:provenance/tools/rar_core_plot.py" > rar_core_plot.py
sha256sum revision.txt job.sbatch policy.txt photometry.txt rings.json rar*.py durations.csv > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
py=/home/kjhan/miniconda3/bin/python
"$py" -Bs rar_core_plot.py > summary.txt
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 summary.txt plotted.csv sensitivity.csv core_separation.pdf > artifacts.sha256
echo CORE_PLOT_CHECKED > COMPLETE
