#!/bin/bash
#SBATCH --job-name=rar-fire-ppower
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_pairpower_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_pairpower_%j.err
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
cmp "$0" <(show tools/rar_fire_pairpower.sbatch)
out=$base/rar_fire_pairpower_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Test acceleration signs in noisy mock m11b maps at the baryon-selected pair. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_fire_pairpower.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_signtransfer_1798550_0
use "$d"
(cd "$base/$d";sha256sum --strict --status -c data.sha256)
cp "$base/$d"/{native,reference,stencil,observation,photo}.py .
cp "$base/$d"/*.csv .
ln -s "$base/$d"/{m11b,scores,trials_out}.npz .
sed '/^with ThreadPoolExecutor/,$d' "$base/$d/task.py" >transfer.py
show results/rar_fire_hostpairs_1798606/census.csv >census.csv
show results/rar_fire_hostaperture_1798620/selected.csv >selected.csv
show results/rar_fire_signrates_1798569/thresholds.csv >thresholds.csv
export MPLCONFIGDIR="$out/.mpl"
sha256sum *.py *.npz *.txt job.sbatch *.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py 0 >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq PAIR_POWER_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt power.csv angles.csv power.png power.pdf >artifacts.sha256
echo PAIR_POWER_VERIFIED >COMPLETE
