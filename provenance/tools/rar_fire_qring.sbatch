#!/bin/bash
#SBATCH --job-name=rar-fire-qring
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qring_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qring_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(show tools/rar_fire_qring.sbatch)
out=$base/analysis/rar_fire_qring_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 m11q stellar axes and azimuthal DM forces. No target spectra or simulation outputs. 1 GiB disk allowance.' >policy.txt
d=$base/analysis/rar_fire_qmass_1795685
cmp "$d/artifacts.sha256" <(show results/rar_fire_qmass_1795685/artifacts.sha256)
(cd "$d";grep -Fxq 'FIRE_CORE_CLEAN_RADII m11q_res880 FULL_50' COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$d"/{host.json,metadata.json,enclosed.npz,remote.py,census.py,probe.py,probe.tsv} .
show tools/rar_fire_qring.py >ring.py
sha256sum metadata.json host.json enclosed.npz probe.tsv *.py job.sbatch revision.txt policy.txt >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB ring.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M11Q_RING_FORCE_VERIFIED progress.txt
sha256sum ring.py job.sbatch inputs.sha256 revision.txt policy.txt progress.txt ranges.tsv geometry.json rings.npz forces.csv >artifacts.sha256
echo M11Q_RING_FORCE_VERIFIED >COMPLETE
