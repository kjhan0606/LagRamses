#!/bin/bash
#SBATCH --job-name=rar-tier-stage
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_fields_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_fields_%j.err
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
cmp "$0" <(show tools/peak_tier_fields.sbatch)
mode=$2
out=$base/initial_conditions/peak_tier_fields_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_tier_plan_2026-12-21.md >plan.md
show tools/peak_tier_fields.py >task.py
for f in lcdm_g434_trace_density lcdm_g434_metal_layout;do show tools/$f.py >"$f.py";done
case "$mode" in
trial)
    ln -s "$base/initial_conditions/peak_tier_ic_1799986" zoom
    cmp zoom/artifacts.sha256 <(show results/peak_tier_ic_1799986/artifacts.sha256)
    budget=536870912 ;;
pilot)
    ln -s "$base/initial_conditions/peak_tier_ic_1800013" zoom
    audit=$base/analysis/peak_tier_check_1800032
    test "$audit/zoom" -ef zoom
    grep -Fxq 'TIER_COVERAGE_VERIFIED pilot' "$audit/COMPLETE"
    grep -Fxq d599b06a0677fcfc47f89c689e32adf0af8931f0 "$audit/revision.txt"
    grep -Fxq 2e2e803738de62e74dd3ef831ad852f4eeb446b0 zoom/revision.txt
    (cd "$audit";test ! -e FAILED;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cp "$audit/summary.json" coverage.json
    sample=$base/initial_conditions/peak_tier_fields_$3
    grep -Fxq 'TIER_FIELDS_STAGED trial' "$sample/COMPLETE"
    (cd "$sample";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
    cmp "$sample/task.py" task.py
    budget=8589934592 ;;
*) exit 2 ;;
esac
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((2*budget))
echo "GRAFIC staging $mode. New composition fields only. No evolution, snapshots or backups. Budget=$budget free=$free" >policy.txt
(cd zoom;test ! -e FAILED;grep -Fxq "TIER_VERIFIED $mode" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 products.sha256 inputs.sha256)
sha256sum job.sbatch revision.txt plan.md policy.txt *.py zoom/{artifacts,products}.sha256 >inputs.sha256
if [[ $mode == pilot ]];then sha256sum coverage.json "$audit/artifacts.sha256" >>inputs.sha256;fi
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
cmp q/registration.json l/registration.json
sha256sum --strict --status -c inputs.sha256
sha256sum {q,l}/ic*/ic_* >fields.sha256
stat -c %s -- {q,l}/ic*/ic_* |awk '{s+=$1}END{printf "%.0f\n",s}' >storage_bytes.txt
test "$(cat storage_bytes.txt)" -lt "$budget"
sha256sum job.sbatch revision.txt inputs.sha256 fields.sha256 plan.md policy.txt storage_bytes.txt summary.json {q,l}/registration.json l/matched.json l/selected_inputs.sha256 >artifacts.sha256
echo "TIER_FIELDS_STAGED $mode" >COMPLETE
