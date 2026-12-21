#!/bin/bash
#SBATCH --job-name=rar-mwsplit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --array=0-2%2
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwsplit_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwsplit_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_mwsplit.sbatch)
out=$base/rar_fire_mwsplit_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Public FIRE-2 snapshot 600 in-memory projected heights and gas velocity decomposition. No new snapshots, observed velocities or backups. 1 GiB disk budget per host.' >policy.txt
show tools/rar_fire_mwsplit.py >task.py
show tools/rar_fire_remote.py >remote.py
show fire_mwtest_split_plan_2026-12-21.md >plan.md
names=(m12i m12f m12m)
host=${names[SLURM_ARRAY_TASK_ID]}
echo "$host" >host.txt
p=rar_fire_mwpin_1799856
cmp "$base/$p/artifacts.sha256" <(show results/$p/artifacts.sha256)
(cd "$base/$p";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
show results/$p/$host.json >pin.json
cmp pin.json "$base/$p/$host.json"
ref=$base/rar_fire_donorgas_1797763
cmp "$ref/inputs.sha256" <(show results/rar_fire_donorgas_1797763/inputs.sha256)
(cd "$ref";sha256sum --strict --status -c inputs.sha256)
cp "$ref"/{native,reference,stencil}.py .
cmp native.py <(show tools/rar_fire_nativefield.py)
d=rar_fire_mwfield_1799867_$SLURM_ARRAY_TASK_ID
show results/$d/audit.json >audit.json
show results/$d/rings.csv >original.csv
show results/$d/artifacts.sha256 >original.sha256
grep -E ' (audit.json|rings.csv)$' original.sha256 | sed 's/rings.csv$/original.csv/' | sha256sum --strict --status -c -
show tools/rar_fire_mwsky.py >sky.py
prev=rar_fire_mwsky_1800050_$SLURM_ARRAY_TASK_ID
show results/$prev/recovered.csv >reference_rings.csv
show results/$prev/artifacts.sha256 |grep ' recovered.csv$' | sed 's/recovered.csv$/reference_rings.csv/' | sha256sum --strict --status -c -
show results/$prev/inputs.sha256 |grep ' task.py$' | sed 's/task.py$/sky.py/' | sha256sum --strict --status -c -
sha256sum *.py *.txt reference_rings.csv plan.md pin.json audit.json original.csv original.sha256 job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MW_SPLIT_VERIFIED progress.txt
sha256sum *.txt job.sbatch inputs.sha256 ranges.tsv terms.csv increments.csv >artifacts.sha256
echo MW_SPLIT_VERIFIED >COMPLETE
