#!/bin/bash
#SBATCH --job-name=rar-rar5088
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_rar5088_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_rar5088_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_rar5088.sbatch)
out=$base/rar_rar5088_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'NGC 5088 RAR from validated gravity tables and halo draws. No observed velocities, spectra, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_rar5088.py >task.py
d=$base/rar_ir5088_1799144
cmp "$d/artifacts.sha256" <(show results/rar_ir5088_1799144/artifacts.sha256)
(cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$d"/{rar_p2_s4g_force.py,rar_paper2_wallaby*.py,ngc2403_fr02_periodic_boxes.py,hmf.csv,s4g.csv,merged_audit.csv,geometry.csv,gravity.csv,contrasts.csv} .
export MPLCONFIGDIR="$out/.mpl"
sha256sum *.py job.sbatch *.txt *.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq RAR5088_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt rar.csv matched.csv residuals.png residuals.pdf >artifacts.sha256
echo RAR5088_VERIFIED >COMPLETE
