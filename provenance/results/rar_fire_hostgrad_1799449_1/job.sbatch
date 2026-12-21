#!/bin/bash
#SBATCH --job-name=rar-hostgrad
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --array=0-7%3
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_hostgrad_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_hostgrad_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_hostgrad.sbatch)
out=$base/rar_fire_hostgrad_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Diagnose sensitivity to the imposed gas profile in each host. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_fire_hostgrad.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_donorgas_1797763
use "$d"
grep -Fxq FIRE_DONOR_GAS_VERIFIED "$base/$d/COMPLETE"
names=(m11b m11c m11d m11e m11h m11i m11q m11v)
host=${names[SLURM_ARRAY_TASK_ID]}
echo "$host" >host.txt
cp "$base/$d"/{native,reference,stencil}.py .
cmp native.py <(show tools/rar_fire_nativefield.py)
ln -s "$base/$d/$host.npz" particles.npz
src=$base/rar_fire_radtransfer_1799386_$SLURM_ARRAY_TASK_ID
grep -Fxq RADIAL_TRANSFER_VERIFIED "$src/COMPLETE"
grep -Fxq 6e1a1d157f763b28ee15f04cef7e70b07afa953f "$src/revision.txt"
cmp host.txt "$src/host.txt"
test particles.npz -ef "$src/particles.npz"
(cd "$src";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/{direction.csv,contrast.csv,profiles.csv,response.py} .
show fire_response_scale_plan_2026-12-21.md >plan.md
sha256sum *.py *.csv *.npz *.txt job.sbatch plan.md "$src/artifacts.sha256" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$host" >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq HOST_GRADIENT_VERIFIED progress.txt
sha256sum job.sbatch revision.txt host.txt inputs.sha256 policy.txt progress.txt sensitivity.csv annuli.csv >artifacts.sha256
echo HOST_GRADIENT_VERIFIED >COMPLETE
