#!/bin/bash
#SBATCH --job-name=rar-m11b-cross
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_cross_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_cross_%j.err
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
cmp "$0" <(show tools/rar_m11b_cross.sbatch)
out=$base/rar_m11b_cross_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Compare static fields in the existing m11b gas layer. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_m11b_cross.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_series_1797976_2
use "$d"
(cd "$base/$d";sha256sum --strict --status -c energy.sha256)
cp "$base/$d"/{native,reference,stencil}.py .
ln -s "$base/$d"/{cells.npz,energy.npy} .
show results/$d/moments.csv >moments.csv
show results/rar_fire_corebalance_1798000_2/accel.csv >accel.csv
d=rar_m11b_past_1798367
use "$d"
(cd "$base/$d";sha256sum --strict --status -c data.sha256)
ln -s "$base/$d/past.npz" .
for k in 8 9;do
    d=rar_m11b_leaf_1798376_$k
    use "$d"
    (cd "$base/$d";sha256sum --strict --status -c binary.sha256)
    ln -s "$base/$d/sample.npz" "leaf$k.npz"
done
show fire_m11b_crossing_plan_2026-12-21.md >plan.md
sha256sum *.py *.npz *.npy *.txt job.sbatch *.csv plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M11B_CROSS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt census.csv pairs.csv profiles.csv >artifacts.sha256
echo M11B_CROSS_VERIFIED >COMPLETE
