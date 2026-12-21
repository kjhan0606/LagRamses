#!/bin/bash
#SBATCH --job-name=rar-force-regions
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_regions_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_regions_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_force_regions.sbatch)
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_force_regions_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_force_regions_plan_2026-12-21.md >plan.md
echo 'Analysis of force and velocity tables only. No snapshots or backups. 128 MiB allowance.' >policy.txt
show tools/peak_force_regions.py >task.py
stage(){
    local epoch=$1 type=$2 id=$3
    local src=results/peak_force_${type}_$id
    mkdir -p "$epoch/$type"
    (cd "$epoch/$type"
     show "$src/COMPLETE" >COMPLETE
     grep -Fxq "FORCE_${type^^}_VERIFIED $epoch" COMPLETE
     show "$src/artifacts.sha256" >artifacts.sha256
     while read -r sha name;do
         [[ $name =~ ^[a-z0-9_]+\.[a-z0-9]+$ ]]
         show "$src/$name" >"$name"
     done <artifacts.sha256
     sha256sum --strict --status -c artifacts.sha256)
}
stage early terms 1799360
stage late terms 1799366
stage early grid 1799427
stage late grid 1799446
stage early flow 1799437
stage late flow 1799455
cmp early/terms/positions.tsv late/terms/positions.tsv
sha256sum job.sbatch plan.md revision.txt policy.txt task.py {early,late}/*/* >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt plan.md summary.json *.csv >artifacts.sha256
echo FORCE_REGIONS_VERIFIED >COMPLETE
