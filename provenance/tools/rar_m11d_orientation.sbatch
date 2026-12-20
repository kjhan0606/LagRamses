#!/bin/bash
#SBATCH --job-name=rar-m11d-orient
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11d_orientation_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11d_orientation_%j.err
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
cmp "$0" <(show tools/rar_m11d_orientation.sbatch)
out=$base/rar_m11d_orientation_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Test m11b sign measurements across the existing simulated FIRE gas maps. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_m11d_orientation.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_signtransfer_1798550_2
use "$d"
(cd "$base/$d";sha256sum --strict --status -c data.sha256)
cp "$base/$d"/{native,reference,stencil,observation,photo}.py .
cp "$base/$d"/*.csv .
ln -s "$base/$d"/{m11d,trials_out}.npz .
sed '/^def run(key):/,$d' "$base/$d/task.py" >transfer.py
grep -q '^def reduce(' transfer.py
show results/rar_fire_signrates_1798569/thresholds.csv >thresholds.csv
sha256sum *.py *.npz *.txt job.sbatch *.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py 2 >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M11D_ORIENTATION_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt orientation.csv >artifacts.sha256
echo M11D_ORIENTATION_VERIFIED >COMPLETE
