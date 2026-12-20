#!/bin/bash
#SBATCH --job-name=rar-fire-radial
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_radial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_radial_%j.err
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
cmp "$0" <(show tools/rar_fire_radial.sbatch)
out=$base/rar_fire_radial_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Static FIRE controls and gas. Fixed geometry and tracer. No observed targets, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_radial.py >task.py
for name in rar_fire_zones_1797644 rar_fire_window_1797656;do
    src=$base/$name
    cmp "$src/artifacts.sha256" <(show results/$name/artifacts.sha256)
    (cd "$src";sha256sum --strict --status -c artifacts.sha256)
done
cp "$base/rar_fire_zones_1797644/regions.csv" "$base/rar_fire_window_1797656/coverage.csv" .
export MPLCONFIGDIR="$out/mpl"
sha256sum *.py *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_RADIAL_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt forecast.csv radial.png radial.pdf >artifacts.sha256
echo FIRE_RADIAL_VERIFIED >COMPLETE
