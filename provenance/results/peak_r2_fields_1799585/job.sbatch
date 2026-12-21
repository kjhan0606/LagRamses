#!/bin/bash
#SBATCH --job-name=rar-r2-fields
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_fields_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_fields_%j.err
set -Eeuo pipefail
module purge && module load python/3.11
umask 077
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_r2_fields.sbatch)
out=$base/initial_conditions/peak_r2_fields_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
free=$(df -B1 --output=avail .|tail -1)
budget=6442450944
(( free > 2*budget ))
echo "Stage z99 wide GRAFIC fields. No evolution, snapshots or backups. Budget=$budget free=$free" >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_r2_fields_plan_2026-12-21.md >plan.md
ln -s "$base/initial_conditions/peak_r2_zoom_1799475" zoom
ln -s "$base/analysis/peak_r2_check_1799490" audit
test audit/zoom -ef zoom
(cd audit
 test ! -e FAILED
 grep -Fxq 'R2_COVERAGE_VERIFIED wide' COMPLETE
 grep -Fxq ec2275b4783e0416bccf96498f3a8d7d1f4afc2c revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_r2_check.sbatch")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd zoom
 test ! -e FAILED
 grep -Fxq PAIRED_R2_L11_GENERATED COMPLETE
 grep -Fxq 4763613f638d15531b23f65720bbdbc31ff04d0d revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 products.sha256)
cp audit/summary.json coverage.json
for name in peak_r2_fields lcdm_g434_metal_layout lcdm_g434_trace_density;do
    show tools/$name.py >"$name.py"
done
sha256sum *.py job.sbatch revision.txt plan.md policy.txt coverage.json audit/artifacts.sha256 zoom/{artifacts,products}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_r2_fields.py > summary.json
cmp q/registration.json l/registration.json
sha256sum --strict --status -c inputs.sha256
sha256sum origin_L*.npy {q,l}/ic*/ic_* >fields.sha256
/home/kjhan/miniconda3/bin/python -IsB - "$budget" <<'PY'
from pathlib import Path
import sys
paths = list(Path(".").glob("?/ic*/ic_*")) + list(Path(".").glob("origin_L*.npy"))
size = sum(p.stat().st_size for p in paths if not p.is_symlink())
assert 0 < size < int(sys.argv[1])
Path("storage_bytes.txt").write_text(str(size)+"\n")
PY
sha256sum job.sbatch revision.txt inputs.sha256 fields.sha256 plan.md policy.txt coverage.json storage_bytes.txt summary.json {q,l}/registration.json l/matched.json l/selected_inputs.sha256 >artifacts.sha256
echo R2_GRAFIC_STAGED >COMPLETE
