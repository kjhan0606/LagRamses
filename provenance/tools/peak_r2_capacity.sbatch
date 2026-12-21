#!/bin/bash
#SBATCH --job-name=rar-r2-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_capacity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_capacity_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=wide
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_r2_capacity.sbatch)
out=$base/analysis/peak_r2_capacity_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_r2_fields_plan_2026-12-21.md >plan.md
echo "$mode GRAFIC coverage only. No evolution, snapshots or backups. 512 MiB allowance." >policy.txt
show tools/peak_r2_capacity.py >task.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
show results/peak_qpp_first_l_1790426/summary.json >compact.json
show results/peak_qpp_first_l_1790426/artifacts.sha256 |awk '$2=="summary.json"{print $1"  compact.json"}'|sha256sum --strict --status -c -
ln -s "$base/initial_conditions/peak_qpp_fields_1790387" compact
ln -s "$base/initial_conditions/peak_r2_fields_1799585" wide
cmp compact/artifacts.sha256 <(show results/peak_qpp_fields_1790387/artifacts.sha256)
cmp wide/artifacts.sha256 <(show results/peak_r2_fields_1799585/artifacts.sha256)
grep -Fxq QPP_PAIRED_FIELDS_STAGED compact/COMPLETE
grep -Fxq R2_GRAFIC_STAGED wide/COMPLETE
for d in compact wide;do
    (cd "$d";test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 fields.sha256)
done
sha256sum job.sbatch revision.txt *.py plan.md policy.txt compact.json {compact,wide}/{fields,artifacts}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json >artifacts.sha256
echo R2_CAPACITY_VERIFIED >COMPLETE
