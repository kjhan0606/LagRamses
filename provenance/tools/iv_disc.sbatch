#!/bin/bash
#SBATCH --job-name=rar-iv-disc-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_disc_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_disc_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_disc.sbatch)
src=$base/runs/iv_live_1894557
rad=$base/analysis/iv_radial_1894598
projection=$base/analysis/iv_spectrum_1894589
work=$base/analysis/iv_budget_1894630
grep -Fxq IV_LIVE_20myr_VERIFIED "$src/COMPLETE"
grep -Fxq IV_RADIAL_20myr_VERIFIED "$rad/COMPLETE"
grep -Fxq IV_SPECTRUM_live_VERIFIED "$projection/COMPLETE"
grep -Fxq IV_BUDGET_all_VERIFIED "$work/COMPLETE"
out=$base/analysis/iv_disc_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 268435456
for d in "$src" "$rad" "$projection" "$work"; do
    (cd "$d"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256; sha256sum "$d/artifacts.sha256") >>parents.sha256
done
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/iv_disc.py >iv_disc.py
cp "$src/delta.json" "$rad/response.csv" "$work/budget.json" "$work/terms.csv" "$projection/recovery.csv" .
for m in weak strong halo; do
    mkdir "$m"
    cp "$src/$m/final.csv" "$m/"
done
sha256sum job.sbatch revision.txt iv_disc.py parents.sha256 *.csv *.json */final.csv >inputs.sha256
export MPLCONFIGDIR="$out/mpl"
/home/kjhan/miniconda3/bin/python -sB iv_disc.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 disc.png disc.pdf >artifacts.sha256
echo IV_DISC_VERIFIED >COMPLETE
