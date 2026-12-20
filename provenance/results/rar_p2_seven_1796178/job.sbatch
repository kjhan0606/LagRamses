#!/bin/bash
#SBATCH --job-name=rar-p2-seven
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_seven_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_seven_%j.err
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
cmp "$0" <(show tools/rar_p2_seven.sbatch)
out=$base/rar_p2_seven_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_map_transfer_1795190
cmp "$src/artifacts.sha256" <(show results/rar_p2_map_transfer_1795190/artifacts.sha256)
(cd "$src";grep -Fxq BLIND_MAP_TRANSFER_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for f in DR1_counts DR2H_counts DR1_images;do ln -s "$src/$f" .;done
cp "$src"/{DR*.csv,rings.csv,summary.csv,fields.csv,*.py} .
show tools/rar_p2_seven.py >task.py
py=/home/kjhan/miniconda3/bin/python
grep -Fxq '    rings = np.arange(ring_count) + .5' rar_paper2_wallaby_force.py
sed 's/^    rings = np.arange(ring_count) + .5$/    rings = np.arange(1, 641) \/ 64./' rar_paper2_wallaby_force.py >dense.py
show results/rar_fire_beam_1795303/profile.csv >pilot.csv
sha256sum *.py *.csv job.sbatch revision.txt policy.txt "$src"/{inputs.sha256,artifacts.sha256} >inputs.sha256
"$py" -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq SEVEN_FIELDS_VERIFIED progress.txt
sha256sum task.py dense.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt selection.csv force.npz >artifacts.sha256
echo SEVEN_FIELDS_VERIFIED >COMPLETE
