#!/bin/bash
#SBATCH --job-name=rar-stags
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --array=0-2%2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_stags_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_stags_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_stags.sbatch)
out=$base/rar_fire_stags_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Check the two stellar labels against the archived 20 kpc cutout. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_fire_stags.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_donorgas_1797763
use "$d"
grep -Fxq FIRE_DONOR_GAS_VERIFIED "$base/$d/COMPLETE"
names=(m11b m11c m11h)
host=${names[SLURM_ARRAY_TASK_ID]}
echo "$host" >host.txt
ln -s "$base/$d/$host.npz" .
case $host in
    m11b) show results/rar_fire_expand_1797057/m11b_ranges.tsv >pin.tsv;;
    m11h) show results/rar_fire_expand_1797055/m11h_ranges.tsv >pin.tsv;;
    m11c) show results/rar_fire_mhdpins_1797355/m11c.json >pin.json;;
esac
show tools/rar_fire_remote.py >remote.py
show fire_stellar_split_plan_2026-12-21.md >plan.md
sha256sum *.py *.npz *.txt job.sbatch pin.* plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq STELLAR_TAGS_VERIFIED progress.txt
sha256sum tags.npz >tags.sha256
sha256sum job.sbatch revision.txt host.txt policy.txt inputs.sha256 progress.txt ranges.tsv tags.sha256 >artifacts.sha256
echo STELLAR_TAGS_VERIFIED >COMPLETE
