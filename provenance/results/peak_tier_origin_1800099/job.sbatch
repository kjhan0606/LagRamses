#!/bin/bash
#SBATCH --job-name=rar-t14-origin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_origin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_origin_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_tier_origin.sbatch)
out=$base/analysis/peak_tier_origin_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_tier_2026-12-21.md >plan.md
mode=$2
echo "Map $mode source cells to the raw and buffered masks. No simulations, snapshots or backups." >policy.txt
show tools/peak_tier_origin.py >task.py
for f in peak_idtrace peak_r2_capacity lcdm_g434_trace_density;do show "tools/$f.py" >"$f.py";done
ln -s "$base/initial_conditions/peak_tier_fields_1800054" tier
cmp tier/artifacts.sha256 <(show results/peak_tier_fields_1800054/artifacts.sha256)
cmp tier/coverage.json <(show results/peak_tier_check_1800032/summary.json)
(cd tier; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 fields.sha256)
sha256sum job.sbatch revision.txt policy.txt plan.md *.py tier/{artifacts,fields}.sha256 >inputs.sha256
if [[ $mode == parent ]];then
    ln -s "$base/analysis/peak_idtrace_1799921" trace
    grep -Fxq IDTRACE_PARENT trace/COMPLETE
    grep -Fxq b533ec1c6831b2e3b29277002dd19697d9d79878 trace/revision.txt
    (cd trace;test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    ref=$base/analysis/peak_tier_origin_$3
    grep -Fxq "TIER_ORIGINS geometry" "$ref/COMPLETE"
    (cd "$ref";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp task.py "$ref/task.py"
    cp "$ref/summary.json" reference.json
    sha256sum reference.json trace/artifacts.sha256 >>inputs.sha256
fi
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json >artifacts.sha256
echo "TIER_ORIGINS $mode" >COMPLETE
