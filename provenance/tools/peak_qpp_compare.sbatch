#!/bin/bash
#SBATCH --job-name=rar-qpp-compare
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_compare_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_compare.sbatch")
q=$base/runs/peak_qpp_early_q_1790529
l=$base/runs/peak_qpp_early_l_1790530
target=0.01007596192292711
pilot=$base/analysis/peak_calibrated_segment_compare_pilot_1782544
out=$base/analysis/peak_qpp_compare_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
for model in q l;do
    (cd "${!model}"
     grep -Fxq "QPP_EARLY_VERIFIED $model" COMPLETE
     grep -Fxq 5a141a311a4a8621474941bea49ddac3d6a94ed8 revision.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
done
cmp "$q/site.json" "$l/site.json"
cp "$q/site.json" site.json
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
(cd "$pilot";grep -Fxq CALIBRATED_SEGMENT_COMPARISON_PILOT_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for name in peak_calibrated_segment_compare peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
    cmp "$name.py" "$pilot/$name.py"
done
qfile=$q/output_00001/data_00001.h5
lfile=$l/output_00001/data_00001.h5
step=8
sha256sum job.sbatch revision.txt site.json *.py "$q"/{summary.json,full.sha256,artifacts.sha256} \
    "$l"/{summary.json,full.sha256,artifacts.sha256} "$pilot"/{summary.json,artifacts.sha256} > inputs.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB - "$step" "$target" "$q/summary.json" "$l/summary.json" <<'PYTHON'
import json, math, sys
from pathlib import Path
q,l=[json.loads(Path(path).read_text()) for path in sys.argv[3:]]
assert q['checkpoint_step']==int(sys.argv[1])
site=json.loads(Path('site.json').read_text())
assert site['site']=='q_PP' and site['original_xyz']==[244,168,81]
for a in (q['aexp'][7], l['epochs'][-1]):
    assert math.isclose(a,float(sys.argv[2]),rel_tol=1e-10)
PYTHON
"$py" -sB peak_calibrated_segment_compare.py test > test.json
"$py" -sB peak_calibrated_segment_compare.py "$qfile" "$lfile" "$target" > summary.json
"$py" -IsB - <<'PY'
import json
from pathlib import Path
r=json.loads(Path('summary.json').read_text())
assert r['aexp']==.01007596192292711
assert r['q']['tagged'] > 0 and r['l']['tagged'] > 0
for key in ('increments_ms2','increments_kms'):
    for sep in ('1','4','16'):
        for cut in ('1','3','6'):
            row=r[key][sep][cut]
            assert row['reference']=='lcdm' and row['pairs']>0 and row['reference_rms']>0
            assert abs(row['cosine']) <= 1 + 1e-12
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 site.json test.json summary.json > artifacts.sha256
echo QPP_EARLY_FIELDS_VERIFIED > COMPLETE
