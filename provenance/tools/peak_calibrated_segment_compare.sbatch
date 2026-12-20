#!/bin/bash
#SBATCH --job-name=rar-q-l-cal-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_segment_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_segment_compare_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_calibrated_segment_compare.sbatch")
step=${2:-160}
test "$#" -le 4
case "$step" in
    160) producer=${3:-1789254}; lcdm=${4:-1782492} ;;
    320) producer=${3:-1789313}; lcdm=${4:-1789434} ;;
    *) exit 1 ;;
esac
[[ $lcdm =~ ^[0-9]+$ ]]
l=$base/runs/peak_calibrated_lsegment_$lcdm
pilot=$base/analysis/peak_calibrated_segment_compare_pilot_1782544
out=$base/analysis/peak_calibrated_segment_compare_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_q320_route.py" >peak_q320_route.py
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB peak_q320_route.py "$producer" "$step" >q_route.txt
read -r q num measured first_a <q_route.txt
(cd "$l";grep -Fxq LCDM_REFERENCE_SEGMENT_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$pilot";grep -Fxq CALIBRATED_SEGMENT_COMPARISON_PILOT_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for name in peak_calibrated_segment_compare peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
    cmp "$name.py" "$pilot/$name.py"
done
if [[ -f "$l/q_route.json" ]];then
    cmp q_route.json "$l/q_route.json"
else
    # Only these archived runs predate the explicit producer record.
    [[ $producer:$lcdm == 1789254:1782492 || $producer:$lcdm == 1789313:1789434 ]]
    grep -Fq "  $q/summary.json" "$l/inputs.sha256" || {
        [[ $producer == 1789254 ]]
        test "$q" -ef "$base/runs/peak_calibrated_segment_1782466"
        grep -Fq "  $base/runs/peak_calibrated_segment_1782466/summary.json" "$l/inputs.sha256"
    }
fi
qfile=$q/output_$num/data_$num.h5
lfile=$l/output_00001/data_00001.h5
target=$(cat "$l/epoch.txt")
sha256sum job.sbatch revision.txt q_route.json q_route.txt *.py "$q"/{summary.json,full.sha256,artifacts.sha256} \
    "$l"/{summary.json,epoch.txt,artifacts.sha256} "$pilot"/{summary.json,artifacts.sha256} > inputs.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB - "$step" "$target" "$q/summary.json" "$l/summary.json" <<'PYTHON'
import json, math, sys
from pathlib import Path
q,l=[json.loads(Path(path).read_text()) for path in sys.argv[3:]]
assert q['checkpoint_step']==int(sys.argv[1])
for a in (q['aexp'], l['epochs'][-1]):
    assert math.isclose(a,float(sys.argv[2]),rel_tol=1e-10)
PYTHON
"$py" -sB peak_calibrated_segment_compare.py test > test.json
"$py" -sB peak_calibrated_segment_compare.py "$qfile" "$lfile" "$target" > summary.json
"$py" -IsB - <<'PY'
import json
from pathlib import Path
r=json.loads(Path('summary.json').read_text())
assert .01007596192292711 < r['aexp'] < .02
assert r['q']['tagged'] > 0 and r['l']['tagged'] > 0
for key in ('increments_ms2','increments_kms'):
    for sep in ('1','4','16'):
        for cut in ('1','3','6'):
            row=r[key][sep][cut]
            assert row['reference']=='lcdm' and row['pairs']>0 and row['reference_rms']>0
            assert abs(row['cosine']) <= 1 + 1e-12
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 q_route.json test.json summary.json > artifacts.sha256
echo CALIBRATED_SEGMENT_FIELDS_VERIFIED > COMPLETE
