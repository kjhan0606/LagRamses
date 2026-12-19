#!/bin/bash
#SBATCH --job-name=rar-cal-compare-pilot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_segment_compare_pilot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_segment_compare_pilot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_calibrated_segment_compare_pilot.sbatch")
q=$base/runs/peak_dual_series_1776625
l=$base/runs/peak_zoom_lepoch_1776871
ref=$base/analysis/peak_common_increment_1782171
out=$base/analysis/peak_calibrated_segment_compare_pilot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$q";grep -Fxq DUAL_SERIES_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
(cd "$l";grep -Fxq LCDM_ZOOM_EARLY_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$ref";grep -Fxq COMMON_INCREMENT_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for name in peak_calibrated_segment_compare peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sha256sum job.sbatch revision.txt *.py "$q"/{artifacts.sha256,full.sha256} "$l/artifacts.sha256" "$ref"/{summary.json,artifacts.sha256} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -sB peak_calibrated_segment_compare.py test > test.json
"$py" -sB peak_calibrated_segment_compare.py "$q/output_00001/data_00001.h5" "$l/output_00001/data_00001.h5" 0.01007596192292711 > summary.json
"$py" -IsB - "$ref/summary.json" <<'PY'
import json, math, sys
from pathlib import Path
a=json.loads(Path('summary.json').read_text());b=json.loads(Path(sys.argv[1]).read_text())
assert a['common_cells']==b['common_cells']
for branch in ('q','l'):
    for key in ('aexp','dx_kpc','tagged','origin'):
        assert a[branch][key] == b[branch][key]
for field in ('increments_ms2','increments_kms'):
    for sep in ('1','4','16'):
        for cut in ('1','3','6'):
            x,y=a[field][sep][cut],b[field][sep][cut]
            assert x['pairs']==y['pairs'] and x['reference']==y['reference']
            for key in ('q_rms','reference_rms','ratio','cosine'):
                assert math.isclose(x[key],y[key],rel_tol=1e-11,abs_tol=1e-15)
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 test.json summary.json > artifacts.sha256
echo CALIBRATED_SEGMENT_COMPARISON_PILOT_VERIFIED > COMPLETE
