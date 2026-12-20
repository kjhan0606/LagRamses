#!/bin/bash
#SBATCH --job-name=rar-p2-map-sensitivity
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_map_sensitivity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_map_sensitivity_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_map_sensitivity.sbatch)
out=$base/rar_p2_map_sensitivity_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo "Only integrated emission, channel counts, optical profiles and model accelerations. No measured rotation data, snapshots or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/rar_p2_map_sensitivity.py >sensitivity.py
src=$base/rar_p2_map_transfer_1795190
cmp "$src/artifacts.sha256" <(show results/rar_p2_map_transfer_1795190/artifacts.sha256)
(cd "$src";grep -Fxq BLIND_MAP_TRANSFER_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for f in DR1_counts DR2H_counts DR1_images;do ln -s "$src/$f" .;done
cp "$src"/{DR*.csv,rings.csv,summary.csv,fields.csv,*.py} .
sha256sum job.sbatch revision.txt *.py *.csv "$src"/{inputs.sha256,artifacts.sha256} > inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB sensitivity.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt sensitivity.py inputs.sha256 residuals.csv spherical.csv sensitivity.csv progress.txt >artifacts.sha256
echo MAP_SENSITIVITY_VERIFIED >COMPLETE
