#!/bin/bash
#SBATCH --job-name=rar-fire-moments
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_moments_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_moments_%j.err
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
cmp "$0" <(show tools/rar_fire_moments.sbatch)
out=$base/rar_fire_moments_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read pinned public m11h gas momenta from snapshots 598 and 599. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_moments.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_expand_1797055
use "$d"
use rar_fire_donorgas_1797763
cp "$base/rar_fire_donorgas_1797763"/{native,reference,stencil}.py .
cp "$base/$d"/{remote.py,m11h_host.json,m11h_summary.json} .
ln -s "$base/$d"/m11h_native.npz .
sha256sum *.py *.npz *.json revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_MOMENTS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt ranges.tsv moments.csv >artifacts.sha256
echo FIRE_MOMENTS_VERIFIED >COMPLETE
