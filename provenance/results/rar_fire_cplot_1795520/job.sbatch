#!/bin/bash
#SBATCH --job-name=rar-fire-cplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_cplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_cplot_%j.err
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
cmp "$0" <(show tools/rar_fire_cplot.sbatch)
out=$base/rar_fire_cplot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "J124433 blind analysis. Existing mass profiles only. No observed speeds, snapshots or backups. 1 GiB allowance." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
show tools/rar_fire_cplot.py >plot.py
parent=rar_fire_cube_1795507
src=$base/$parent
cmp "$src/artifacts.sha256" <(show "results/$parent/artifacts.sha256")
(cd "$src";grep -Fxq J124433_FORECAST_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$src"/{test.csv,forecast.json} .
sha256sum test.csv forecast.json plot.py policy.txt revision.txt job.sbatch "$src/artifacts.sha256" >inputs.sha256
export MPLCONFIGDIR=$out/mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum plot.py policy.txt job.sbatch revision.txt inputs.sha256 forecast.pdf forecast.png decisions.pdf decisions.png >artifacts.sha256
echo J124433_NOISE_FIGURE_VERIFIED >COMPLETE
