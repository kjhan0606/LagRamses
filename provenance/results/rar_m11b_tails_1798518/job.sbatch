#!/bin/bash
#SBATCH --job-name=rar-m11b-tails
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_tails_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_tails_%j.err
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
cmp "$0" <(show tools/rar_m11b_tails.sbatch)
out=$base/rar_m11b_tails_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Estimate both sign errors in held-out views of m11b using the existing mock observations. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_m11b_tails.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_m11b_sign_1798509
use "$d"
(cd "$base/$d";sha256sum --strict --status -c data.sha256)
ln -s "$base/$d"/scores.npz .
show results/$d/sign.csv >sign.csv
# Only the image response changed. Verify every unaffected row.
show results/rar_m11b_sign_1798495/sign.csv >before.csv
cmp <(grep -v ',image,' before.csv) <(grep -v ',image,' sign.csv)
sha256sum *.py *.npz *.txt job.sbatch *.csv >inputs.sha256
export MPLCONFIGDIR="$out/.mpl"
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M11B_TAILS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt calibrated.csv views.csv amplitude.csv sign.pdf sign.png >artifacts.sha256
echo M11B_TAILS_VERIFIED >COMPLETE
