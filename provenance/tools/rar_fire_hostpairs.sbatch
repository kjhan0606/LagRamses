#!/bin/bash
#SBATCH --job-name=rar-fire-hpairs
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_hostpairs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_hostpairs_%j.err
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
cmp "$0" <(show tools/rar_fire_hostpairs.sbatch)
out=$base/rar_fire_hostpairs_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Select annuli from the archived FIRE source maps, then compare intrinsic accelerations. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_fire_hostpairs.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_donorgas_1797763
use "$d"
cp "$base/$d"/{core,m11c,m11q,m11v}.csv .
cp "$base/$d"/{native,reference,stencil}.py .
ln -s "$base/$d"/m11?.npz .
show results/rar_p2_firepopulation_1797459/radii.csv >radii.csv
show results/rar_fire_pairs_1797124/candidates.csv >candidates.csv
show results/rar_p2_fireqfield_1797205/choices.csv >pairs_m11q.csv
show results/rar_fire_mhdfield_1797369_1/choices.csv >pairs_m11c.csv
show results/rar_fire_mhdfield_1797369_2/choices.csv >pairs_m11v.csv
show fire_host_pairs_plan_2026-12-21.md >plan.md
sha256sum *.py *.npz *.txt job.sbatch *.csv plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq HOST_PAIRS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt windows.csv choices.csv census.csv scan.csv intrinsic.csv >artifacts.sha256
echo HOST_PAIRS_VERIFIED >COMPLETE
