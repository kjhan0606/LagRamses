#!/bin/bash
#SBATCH --job-name=rar-fire-mix
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mixture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mixture_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(show tools/rar_fire_mixture.sbatch)
out=$base/analysis/rar_fire_mixture_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read only archived synthetic dipoles and off-source noise. No target velocity, simulations, snapshots or backups. 1 GiB disk allowance.' >policy.txt
for key in rar_fire_blank_1795544 rar_fire_sky_1795532;do
    d=$base/analysis/$key
    cmp "$d/artifacts.sha256" <(show results/$key/artifacts.sha256)
    (cd "$d";sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$d"/artifacts.sha256 >>inputs.sha256
done
grep -Fxq J124433_BLANK_VERIFIED "$base/analysis/rar_fire_blank_1795544/COMPLETE"
grep -Fxq J124433_SKY_VERIFIED "$base/analysis/rar_fire_sky_1795532/COMPLETE"
cp "$base/analysis/rar_fire_blank_1795544"/{observed.npz,summary.json,sensitivity.csv} .
cp "$base/analysis/rar_fire_sky_1795532"/{weights.npz,placements.csv} .
show tools/rar_fire_shape.py >shape.py
show tools/rar_fire_mixture.py >mixture.py
sha256sum *.npz summary.json placements.csv sensitivity.csv shape.py mixture.py job.sbatch revision.txt policy.txt >>inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB mixture.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum shape.py mixture.py job.sbatch inputs.sha256 revision.txt policy.txt progress.txt cross.csv summary.csv >artifacts.sha256
echo J124433_MIXTURE_VERIFIED >COMPLETE
