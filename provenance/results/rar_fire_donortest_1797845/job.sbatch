#!/bin/bash
#SBATCH --job-name=rar-fire-dtest
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_donortest_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_donortest_%j.err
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
cmp "$0" <(show tools/rar_fire_donortest.sbatch)
out=$base/rar_fire_donortest_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Existing static FIRE fields. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_donortest.py >task.py
for d in rar_fire_donors_1797748 rar_fire_donorgas_1797763;do
    cmp "$base/$d/artifacts.sha256" <(show results/$d/artifacts.sha256)
    (cd "$base/$d"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$base/rar_fire_donors_1797748"/{curves,results,summary}.csv .
cp "$base/rar_fire_donorgas_1797763"/{rates,angles,rotation}.csv .
export MPLCONFIGDIR="$out/mpl"
sha256sum *.py *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_DONOR_TEST_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt deletions.csv forecasts.csv projected.csv galaxies.csv slopes.pdf slopes.png speeds.csv speed_summary.csv sensitivity.csv projected.pdf projected.png >artifacts.sha256
echo FIRE_DONOR_TEST_VERIFIED >COMPLETE
