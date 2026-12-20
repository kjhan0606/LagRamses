#!/bin/bash
#SBATCH --job-name=rar-fire-off
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_off_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_off_%j.err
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
cmp "$0" <(show tools/rar_fire_off.sbatch)
out=$base/rar_fire_off_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "J124433 blind analysis. Off-source pixels of unrelated cutouts only. No target spectra, snapshots or backups. 1 GiB allowance." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
show tools/rar_fire_off.py >noise.py
show tools/rar_wallaby_mom0_fetch.py >archive.py
parent=rar_fire_sky_1795532
src=$base/$parent
cmp "$src/artifacts.sha256" <(show "results/$parent/artifacts.sha256")
(cd "$src";grep -Fxq J124433_SKY_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$src"/{placements.csv,reference.json,weights.npz} .
ln -s "$src"/{DR1_chan.csv,DR1_counts,DR1_targets.csv,DR1extra_targets.csv,rings.csv} .
sha256sum *.py *.csv reference.json weights.npz job.sbatch revision.txt policy.txt "$src"/{artifacts.sha256,inputs.sha256} >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB noise.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum noise.py archive.py policy.txt job.sbatch revision.txt inputs.sha256 progress.txt fields.csv noise.json >artifacts.sha256
echo J124433_OFF_VERIFIED >COMPLETE
