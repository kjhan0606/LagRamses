#!/bin/bash
#SBATCH --job-name=rar-m12-power
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_power_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_power_%j.err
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
cmp "$0" <(show tools/rar_m12_power.sbatch)
out=$base/rar_m12_power_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Use synthetic spectra only. No particle or observational velocity reads. 1 GiB disk budget.' >policy.txt
show tools/rar_m12_power.py >task.py
d=$base/rar_m12_spectra_1799054
grep -Fxq M12_SPECTRA_VERIFIED "$d/COMPLETE"
for f in artifacts.sha256 templates.sha256;do cmp "$d/$f" <(show results/rar_m12_spectra_1799054/$f);done
(cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 templates.sha256)
cp "$d"/{templates.npz,labels.csv,plan.md,report.json,templates.sha256} .
export MPLCONFIGDIR="$out/.mpl"
sha256sum task.py templates.npz labels.csv plan.md report.json job.sbatch revision.txt policy.txt >inputs.sha256
sha256sum --strict --status -c templates.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M12_POWER_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt closest.csv rates.csv design.json power.png >artifacts.sha256
echo M12_POWER_VERIFIED >COMPLETE
