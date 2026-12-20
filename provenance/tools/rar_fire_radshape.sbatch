#!/bin/bash
#SBATCH --job-name=rar-fire-radshape
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_radshape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_radshape_%j.err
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
cmp "$0" <(show tools/rar_fire_radshape.sbatch)
out=$base/rar_fire_radshape_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read archived FIRE tables only. No simulations, snapshots, backups or observed data. Under 10 MiB.' >policy.txt
show tools/rar_fire_radshape.py >task.py
copy_table(){
    local src=results/rar_fire_$1 file=$2.csv dest=$3.csv expected
    expected=$(show "$src/artifacts.sha256" | awk -v f="$file" '$2==f{print $1}')
    [[ $expected =~ ^[0-9a-f]{64}$ ]]
    show "$src/$file" > "$dest"
    echo "$expected  $dest" | sha256sum --strict --status -c -
}
names=(m11h m11q m11b m11i m11e m11d)
for i in {0..5};do
    name=${names[$i]}
    a=1798000
    b=1798045
    if [[ $i == 0 || $i == 3 ]];then a=1797997;fi
    if [[ $i == 1 ]];then b=1798053;fi
    copy_table corebalance_${a}_$i accel "${name}_accel"
    copy_table projectedstress_${b}_$i profiles "${name}_profiles"
done
copy_table recovery_1798019 primary primary
copy_table maptest_1798062 selected selected
sha256sum *.py *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_RADSHAPE_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt scores.csv grid.csv maps.csv >artifacts.sha256
echo FIRE_RADSHAPE_VERIFIED >COMPLETE
