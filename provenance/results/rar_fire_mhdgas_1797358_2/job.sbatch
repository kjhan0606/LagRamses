#!/bin/bash
#SBATCH --job-name=rar-fire-mhdgas
#SBATCH --partition=normal
#SBATCH --array=0-3%2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:55:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mhdgas_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mhdgas_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_mhdgas.sbatch)
out=$base/rar_fire_mhdgas_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_mhdgas.py >task.py
src=$base/rar_fire_mhdpins_1797355
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_fire_mhdpins_1797355/$h.sha256);done
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq FIRE_MHD_PINS_VERIFIED "$src/COMPLETE"
hosts=(m11a m11c m11v m11b)
host=${hosts[$SLURM_ARRAY_TASK_ID]}
echo "$host" >host.txt
cp "$src/$host.json" pin.json
cp "$src"/{remote.py,plan.md} .
sha256sum *.py plan.md pin.json host.txt revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_MHD_GAS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt audit.json host.txt ledger.tsv native.npz >artifacts.sha256
echo FIRE_MHD_GAS_VERIFIED >COMPLETE
