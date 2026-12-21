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
site=q_PP
case ${2:-early} in
    early)
        q=$base/runs/peak_qpp_early_q_1790529
        l=$base/runs/peak_qpp_early_l_1790530
        target=0.01007596192292711
        step=8
        qfile=$q/output_00001/data_00001.h5
        qrev=5a141a311a4a8621474941bea49ddac3d6a94ed8
        lrev=$qrev
        qflag='QPP_EARLY_VERIFIED q'
        lflag='QPP_EARLY_VERIFIED l'
        result=QPP_EARLY_FIELDS_VERIFIED
        ;;
    p3)
        q=$base/runs/peak_qpp_p3_epoch_q_1793174
        l=$base/runs/peak_qpp_p3_epoch_l_1793175
        target=0.01007596192292711
        step=8
        qfile=$q/output_00001/data_00001.h5
        qrev=e797299bb97274b509d4762aff420380249af955
        lrev=$qrev
        qflag='QPP_P3_EPOCH_VERIFIED q'
        lflag='QPP_P3_EPOCH_VERIFIED l'
        result=QPP_P3_FIELDS_MEASURED
        ;;
    late)
        q=$base/runs/peak_qpp_segment_1790641
        l=$base/runs/peak_qpp_lsegment_1790654
        target=0.011699877790578905
        step=160
        qfile=$q/output_00002/data_00002.h5
        qrev=84b15e84ec3431aa1fdf1b338d0cd3874d5c8e14
        lrev=f8207f2ebfd8f7aca4f111193fcc61ccc905f07a
        qflag=QPP_SEGMENT_VERIFIED
        lflag=QPP_LCDM_SEGMENT_VERIFIED
        result=QPP_SEGMENT_FIELDS_VERIFIED
        ;;
    320)
        qid=${3:-1790730}
        lid=${4:-1790736}
        q=$base/runs/peak_qpp_segment_$qid
        l=$base/runs/peak_qpp_lsegment_$lid
        target=0.01387312356273937
        step=320
        qfile=$q/output_00003/data_00003.h5
        qrev=bef4d6ce61f190be113a4f08f130d8b6c11ff272
        lrev=0c7280beb5d9758c765de7411ad077c0f2684608
        if [[ "$qid:$lid" != 1790730:1790736 ]];then
            [[ $lid =~ ^[0-9]+$ && $lid != 1790736 ]]
            source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_replay_source.sh")
            check_qpp_replay "$qid"
            grep -Fxq "$lid" "$l/AUDITED"
            grep -Fq "  $q/artifacts.sha256" "$l/inputs.sha256"
            cmp "$l/job.sbatch" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_lsegment.sbatch")
            lrev=$rev
        fi
        qflag=QPP_320_VERIFIED
        lflag=QPP_LCDM_320_VERIFIED
        result=QPP_320_FIELDS_VERIFIED
        ;;
    q_split)
        source <(git -C "$repo" show "$rev:provenance/tools/peak_q49_outputs.sh")
        target=0.02000715729523397
        step=621
        result="ZOOM_FIELDS49_VERIFIED q_PP"
        ;;
    l_split)
        site=l_PP
        [[ $# == 3 && $3 =~ ^[0-9]+$ ]]
        q=$base/runs/peak_z49_leg_1799209
        l=$base/runs/peak_zoom_l49_$3
        target=0.02000715729523397
        step=621
        qfile=$q/output_00008/data_00008.h5
        qrev=fd1f22a118fd2f894eecfac143cca9e6a059064e
        lrev=$rev
        qflag="Z49_LEG_VERIFIED l_PP 1796621 621"
        lflag="ZOOM_L49_VERIFIED l_PP"
        result="ZOOM_FIELDS49_VERIFIED l_PP"
        grep -Fxq "$3" "$l/AUDITED"
        grep -Fq "  $q/artifacts.sha256" "$l/inputs.sha256"
        grep -Fq "  chain.json" "$l/inputs.sha256"
        cmp "$l/job.sbatch" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_l49.sbatch")
        ;;
    l_PP|q_PP)
        site=$2
        if [[ $site == l_PP ]];then
            q=$base/runs/peak_zoom_q49_1790789
            l=$base/runs/peak_zoom_l49_1790795
        else
            q=$base/runs/peak_zoom_q49_1790790
            l=$base/runs/peak_zoom_l49_1790796
        fi
        target=0.02000715729523397
        step=621
        qfile=$q/output_00004/data_00004.h5
        qrev=a2d109f8a825745c8531336520167cceb1ff451d
        lrev=46f93b2f94fbffde79f571046c837becab6e0359
        qflag="ZOOM_Q49_VERIFIED $site"
        lflag="ZOOM_L49_VERIFIED $site"
        result="ZOOM_FIELDS49_VERIFIED $site"
        ;;
    *) exit 2 ;;
esac
pilot=$base/analysis/peak_calibrated_segment_compare_pilot_1782544
out=$base/analysis/peak_qpp_compare_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
for model in q l;do
    flag=${model}flag
    source_rev=${model}rev
    (cd "${!model}"
     grep -Fxq "${!flag}" COMPLETE
     grep -Fxq "${!source_rev}" revision.txt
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
lfile=$l/output_00001/data_00001.h5
sha256sum job.sbatch revision.txt site.json *.py "$q"/{summary.json,full.sha256,artifacts.sha256} \
    "$l"/{summary.json,full.sha256,artifacts.sha256} "$pilot"/{summary.json,artifacts.sha256} > inputs.sha256
if [[ ${2:-early} == p3 ]];then
    cmp "$q/stellar.json" "$l/partner.json"
    ref=provenance/results/peak_qpp_compare_1790536
    git -C "$repo" show "$rev:$ref/summary.json" > prior.json
    cmp site.json <(git -C "$repo" show "$rev:$ref/site.json")
    sha256sum prior.json "$l/stellar.json" "$q/stellar.json" >> inputs.sha256
fi
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB - "$step" "$target" "$site" "$q/summary.json" "$l/summary.json" <<'PYTHON'
import json, math, sys
from pathlib import Path
q,l=[json.loads(Path(path).read_text()) for path in sys.argv[4:]]
assert q['checkpoint_step']==int(sys.argv[1])
site=json.loads(Path('site.json').read_text())
assert site['site']==sys.argv[3]
assert site['original_xyz']=={'q_PP':[244,168,81],'l_PP':[210,232,191]}[site['site']]
q_epoch = q['aexp'][7] if q['checkpoint_step'] == 8 else q['aexp']
for a in (q_epoch, l['epochs'][-1]):
    assert math.isclose(a,float(sys.argv[2]),rel_tol=1e-10)
PYTHON
"$py" -sB peak_calibrated_segment_compare.py test > test.json
"$py" -sB peak_calibrated_segment_compare.py "$qfile" "$lfile" "$target" > summary.json
"$py" -IsB - "$target" <<'PY'
import json, sys
from pathlib import Path
r=json.loads(Path('summary.json').read_text())
assert r['aexp']==float(sys.argv[1])
assert r['q']['tagged'] > 0 and r['l']['tagged'] > 0
for key in ('increments_ms2','increments_kms'):
    for sep in ('1','4','16'):
        for cut in ('1','3','6'):
            row=r[key][sep][cut]
            assert row['reference']=='lcdm' and row['pairs']>0 and row['reference_rms']>0
            assert abs(row['cosine']) <= 1 + 1e-12
PY
extra=()
if [[ ${2:-early} == p3 ]];then
    "$py" -IsB - <<'PY' > stability.json
import json, math
from pathlib import Path

old, new = [json.loads(Path(name + ".json").read_text()) for name in ("prior", "summary")]
assert old["aexp"] == new["aexp"]
assert old["common_cells"] == new["common_cells"]
for branch in ("l", "q"):
    for name in ("origin", "tagged"):
        assert old[branch][name] == new[branch][name]
    assert math.isclose(old[branch]["dx_kpc"], new[branch]["dx_kpc"], rel_tol=1e-11)
report = {}
for key in ("increments_ms2", "increments_kms"):
    shifts = []
    for sep in ("1", "4", "16"):
        for cut in ("1", "3", "6"):
            a, b = (r[key][sep][cut] for r in (old, new))
            assert a["pairs"] == b["pairs"] and a["reference"] == b["reference"] == "lcdm"
            shifts.append([abs(b[k]/a[k]-1) for k in ("q_rms", "reference_rms", "ratio")]
                          + [abs(b["cosine"]-a["cosine"])])
    report[key] = dict(zip(("q_rms_relative", "lcdm_rms_relative", "ratio_relative", "cosine_absolute"),
                           map(max, zip(*shifts))))
print(json.dumps(dict(previous=1790536, max_changes=report, comparisons_per_field=len(shifts),
                      scope="Summary statistics at fixed initial resolution before stellar births."),
                 indent=2, allow_nan=False))
PY
    extra=(prior.json stability.json)
fi
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 site.json test.json summary.json "${extra[@]}" > artifacts.sha256
echo "$result" > COMPLETE
