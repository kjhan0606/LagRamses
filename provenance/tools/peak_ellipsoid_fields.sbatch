#!/bin/bash
#SBATCH --job-name=rar-ellipsoid-stage
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_fields_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_fields_%j.err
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
cmp "$0" <(show tools/peak_ellipsoid_fields.sbatch)
mode=ellipsoid
out=$base/initial_conditions/peak_ellipsoid_fields_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_tier_source_2026-12-21.md >plan.md
show tools/peak_tier_fields.py >task.py
for f in lcdm_g434_trace_density lcdm_g434_metal_layout;do show tools/$f.py >"$f.py";done
[[ $2 =~ ^[0-9]+$ && $3 =~ ^[0-9]+$ ]]
ln -s "$base/initial_conditions/peak_ellipsoid_ic_$2" zoom
audit=$base/analysis/peak_ellipsoid_check_$3
test "$audit/zoom" -ef zoom
grep -Fxq 'TIER_COVERAGE_VERIFIED ellipsoid' "$audit/COMPLETE"
grep -Fxq 2e8e664e8a3062f16ef223b23f129b9c8d82d0be "$audit/revision.txt"
grep -Fxq ef9d947397b946aaae49a30d841b0c9bcd08da64 zoom/revision.txt
cmp zoom/job.sbatch <(git -C "$repo" show "$(cat zoom/revision.txt):provenance/tools/peak_ellipsoid_ic.sbatch")
cmp "$audit/job.sbatch" <(git -C "$repo" show "$(cat "$audit/revision.txt"):provenance/tools/peak_ellipsoid_check.sbatch")
cmp "$audit/task.py" <(show tools/peak_tier_check.py)
(cd "$audit";test ! -e FAILED;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$audit/summary.json" coverage.json
cp "$audit/source.csv" .
cmp source.csv <(show results/peak_tier_source_1800306/source.csv)
budget=$((16*1024**3))
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((2*budget))
echo "GRAFIC staging $mode. New composition fields only. No evolution, snapshots or backups. Budget=$budget free=$free" >policy.txt
(cd zoom;test ! -e FAILED;grep -Fxq "TIER_VERIFIED $mode" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 products.sha256 inputs.sha256)
sha256sum job.sbatch revision.txt plan.md policy.txt *.py zoom/{artifacts,products}.sha256 >inputs.sha256
sha256sum coverage.json source.csv "$audit/artifacts.sha256" >>inputs.sha256;
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
cmp q/registration.json l/registration.json
sha256sum --strict --status -c inputs.sha256
sha256sum {q,l}/ic*/ic_* >fields.sha256
stat -c %s -- {q,l}/ic*/ic_* |awk '{s+=$1}END{printf "%.0f\n",s}' >storage_bytes.txt
test "$(cat storage_bytes.txt)" -lt "$budget"
sha256sum job.sbatch revision.txt inputs.sha256 fields.sha256 plan.md policy.txt storage_bytes.txt summary.json {q,l}/registration.json l/matched.json l/selected_inputs.sha256 >artifacts.sha256
echo "TIER_FIELDS_STAGED $mode" >COMPLETE
