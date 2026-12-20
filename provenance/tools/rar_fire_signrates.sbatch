#!/bin/bash
#SBATCH --job-name=rar-fire-srates
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_signrates_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_signrates_%j.err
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
cmp "$0" <(show tools/rar_fire_signrates.sbatch)
out=$base/rar_fire_signrates_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Test m11b sign measurements across the existing simulated FIRE gas maps. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_fire_signrates.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_m11b_sign_1798509
use "$d"
(cd "$base/$d";sha256sum --strict --status -c data.sha256)
ln -s "$base/$d/scores.npz" .
d=rar_fire_donorgas_1797763
use "$d"
cp "$base/$d"/{core,m11c,m11q,m11v}.csv .
for k in {0..6};do
    d=rar_fire_signtransfer_1798550_$k
    use "$d"
    (cd "$base/$d";sha256sum --strict --status -c data.sha256)
    ln -s "$base/$d/trials_out.npz" "sample$k.npz"
    show results/$d/support.csv >"support$k.csv"
done
sha256sum *.py *.npz *.txt job.sbatch *.csv >inputs.sha256
export MPLCONFIGDIR="$out/.mpl"
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_SIGN_RATES_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt rates.csv thresholds.csv views.csv intrinsic.csv summary.csv transfer.pdf transfer.png >artifacts.sha256
echo FIRE_SIGN_RATES_VERIFIED >COMPLETE
