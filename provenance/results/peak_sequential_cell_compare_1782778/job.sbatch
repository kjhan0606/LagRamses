#!/bin/bash
#SBATCH --job-name=rar-seq-cell-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_sequential_cell_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_sequential_cell_compare_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_sequential_cell_compare.sbatch")
old=$base/runs/peak_dual_series_1782177
new=$base/runs/peak_sequential_calibrated_series_1782687
out=$base/analysis/peak_sequential_cell_compare_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$old";grep -Fxq REFERENCE_SERIES_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
(cd "$new";grep -Fxq CALIBRATED_SEQUENTIAL_START_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
for name in peak_sequential_cell_compare test_peak_sequential_cell_compare lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
cmp "$old/effective.nml" "$new/effective.nml"
sha256sum job.sbatch revision.txt *.py "$old"/{artifacts.sha256,full.sha256} "$new"/{artifacts.sha256,full.sha256,comparison.json} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_peak_sequential_cell_compare > test.log 2>&1
"$py" -sB peak_sequential_cell_compare.py "$old/output_00001/data_00001.h5" "$new/output_00001/data_00001.h5" > summary.json
"$py" -IsB - <<'PY'
import json
from pathlib import Path
r=json.loads(Path('summary.json').read_text())
assert r['total_leaves']==47607589 and r['mode_old']==63 and r['mode_new']==127
assert len(r['fields'])==23
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 test.log summary.json > artifacts.sha256
echo SEQUENTIAL_CELL_DIFFERENCES_MEASURED > COMPLETE
