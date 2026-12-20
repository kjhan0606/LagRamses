#!/bin/bash
#SBATCH --job-name=rar-fire-matched
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_matched_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_matched_%j.err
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
cmp "$0" <(show tools/rar_fire_matched.sbatch)
out=$base/rar_fire_matched_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_matched.py >task.py
dir=$base/rar_fire_response_1797108
for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/rar_fire_response_1797108/$h.sha256);done
(cd "$dir";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq FIRE_RESPONSE_VERIFIED "$dir/COMPLETE"
ln -s "$dir"/response.npz .
show results/rar_fire_response_1797108/index.csv >index.csv
show results/rar_fire_extended_1797098/extended.csv >extended.csv
show results/rar_fire_regularity_1797071/projected.csv >projected.csv
for t in comparisons force_checks;do show results/rar_fire_compare_1797080/$t.csv >$t.csv;done
sha256sum *.py *.npz *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_MATCHED_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt views.csv rings.csv injections.csv local.csv summary.csv >artifacts.sha256
echo FIRE_MATCHED_VERIFIED >COMPLETE
