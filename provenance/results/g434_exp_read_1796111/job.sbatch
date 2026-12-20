#!/bin/bash
#SBATCH --job-name=rar-g434-exp-read
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_exp_read_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_exp_read_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g434_exp_read.sbatch)
out=$base/analysis/g434_exp_read_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
ref=$base/analysis/g434_patch_audit_1796063
(cd "$ref";sha256sum --strict --status -c artifacts.sha256 sources.sha256)
cp "$ref"/{minmod.json,summary.json,check.py,g434_qwork.py,reference.json,failure.json,response.csv} .
ln -s "$ref"/rank_*.log .
ln -s "$ref/tests" .
show g434_q279_half.py >verify.py
show g434_patch.py >audit.py
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB verify.py patch
cmp recovery.json "$ref/recovery.json"
"$py" -IsB audit.py patch
cmp patch.json "$ref/patch.json"
"$py" -IsB - <<'PY' >test.log
import sys
sys.path.insert(0, ".")
import audit
audit.steps = range(276, 284)
samples = {(s, r): (1, 0, 0) for s in audit.steps for r in range(1, 17)}
try:
    audit.expansion_coverage(samples, {})
except AssertionError:
    print("REJECT_EMPTY")
else:
    raise RuntimeError("Missing expansion data accepted")
print("FIXED_PATCH_MATCH")
PY
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo 'Read checkpoint 276. No evolution, dumps or backups. Budget 1 GiB.' >policy.txt
show g434_risk.py >measure.py
for file in grid.py late.sha256 late.json reference.csv;do
    git -C "$repo" show "$rev:provenance/results/g434_risk_1795849/$file" >"$file"
done
sha256sum --strict --status -c late.sha256
"$py" -IsB measure.py 276 "$base/runs/qumond_g434_sources_1765640/output_00006/data_00006.h5" --centers
for file in peaks_276.csv census_276.csv site_276.json;do
    cmp "$file" <(git -C "$repo" show "$rev:provenance/results/g434_risk_1795849/$file")
done
test "$(wc -l < centers_276.csv)" -eq 19
sha256sum job.sbatch revision.txt verify.py audit.py test.log policy.txt measure.py grid.py late.sha256 late.json reference.csv peaks_276.csv census_276.csv site_276.json centers_276.csv >artifacts.sha256
echo EXPANSION_READER_CONTROL_VERIFIED >COMPLETE
