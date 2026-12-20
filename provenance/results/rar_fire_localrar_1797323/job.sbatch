#!/bin/bash
#SBATCH --job-name=rar-fire-localrar
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_localrar_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_localrar_%j.err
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
cmp "$0" <(show tools/rar_fire_localrar.sbatch)
out=$base/rar_fire_localrar_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_localrar.py >task.py
src=$base/rar_p2_firepairnoise_1797146
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_p2_firepairnoise_1797146/$h.sha256);done
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq PAIR_NOISE_VERIFIED "$src/COMPLETE"
ln -s "$src"/raw.npz .
ln -s "$src"/{maps,m11b_native}.npz .
cp "$src"/{native,observation,photo,reference,stencil}.py .
cp "$src"/{candidates,comparisons,extended,force_checks,projected,trials,views}.csv .
sed '/^with np.load("m11b_native.npz"/,$d' "$src"/task.py >pairs.py
grep -q '^def measure(' pairs.py
! grep -q '^with ThreadPoolExecutor' pairs.py
sha256sum *.py *.npz *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_LOCAL_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt local.npz clean.csv intrinsic.csv >artifacts.sha256
echo FIRE_LOCAL_VERIFIED >COMPLETE
