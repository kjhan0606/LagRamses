#!/bin/bash
#SBATCH --job-name=rar-tracers
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_tracers_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_tracers_%j.err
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
cmp "$0" <(show tools/rar_fire_tracers.sbatch)
out=$base/rar_fire_tracers_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Project circular speeds with fixed and varying neutral brightness. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_fire_tracers.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_donorgas_1797763
use "$d"
grep -Fxq FIRE_DONOR_GAS_VERIFIED "$base/$d/COMPLETE"
cp "$base/$d"/{native,reference,stencil,regular,projection}.py .
cp "$base/$d/rotation.csv" .
show fire_gas_transfer_plan_2026-12-21.md >plan.md
names=(m11b m11c m11d m11e m11h m11i m11q m11v)
for i in {0..7};do
    host=${names[i]}
    src=$base/rar_fire_radtransfer_1799386_$i
    grep -Fxq RADIAL_TRANSFER_VERIFIED "$src/COMPLETE"
    grep -Fxq "$host" "$src/host.txt"
    grep -Fxq 6e1a1d157f763b28ee15f04cef7e70b07afa953f "$src/revision.txt"
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp "$src/task.py" <(show tools/rar_fire_radtransfer.py)
    test "$src/particles.npz" -ef "$base/$d/$host.npz"
    ln -s "$base/$d/$host.npz" .
    for f in direction profiles contrast;do cp "$src/$f.csv" "${host}_$f.csv";done
done
sha256sum *.py *.npz *.txt job.sbatch *.csv plan.md "$base"/rar_fire_radtransfer_1799386_?/artifacts.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq TRACER_TRANSFER_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt intrinsic.csv views.csv summary.csv >artifacts.sha256
echo TRACER_TRANSFER_VERIFIED >COMPLETE
