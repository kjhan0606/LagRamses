#!/bin/bash
#SBATCH --job-name=rar-common-inc
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_common_increment_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_common_increment_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_common_increment_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_common_increment_shared.sbatch")
[[ $2 == reference && ${3:-} =~ ^[0-9]+$ && ${4:-} =~ ^[0-9]+$ ]]
cp "$0" job.sbatch
echo "$1" > revision.txt
echo "$2" > mode.txt
for p in peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    cmp <(git -C "$repo" show "b72b45a7:provenance/tools/$p.py") <(git -C "$repo" show "$1:provenance/tools/$p.py")
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
sha256sum *.py > inputs.sha256
if [[ $2 == pair || $2 == reference || $2 == pilot_fields ]];then
    if [[ $2 == reference ]];then
        ln -s "$base/runs/peak_dual_series_$3" q
        ln -s "$base/runs/peak_zoom_lepoch_$4" l
        grep -Fxq REFERENCE_SERIES_VERIFIED q/COMPLETE
        grep -Fxq LCDM_REFERENCE_EARLY_VERIFIED l/COMPLETE
        cmp q/revision.txt l/revision.txt
        sha256sum {q,l}/output_00001/info_00001.txt >> inputs.sha256
    else
        ln -s "$base/runs/peak_dual_series_1776625" q
        ln -s "$base/runs/peak_zoom_lepoch_1776871" l
        grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
        grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l/COMPLETE
    fi
    (cd q;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
    (cd l;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    for level in {8..14};do
        cmp -i 52 q/ic$level/ic_pvar_00014 l/ic$level/ic_pvar_00013
    done
    sha256sum q/full.sha256 {l,q}/{artifacts.sha256,effective.nml} >> inputs.sha256
elif [[ $2 == newton ]];then
    ln -s "$base/runs/peak_dual_series_1776625" q
    ln -s "$base/runs/peak_dual_newton_1777551" n
    grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
    grep -Fxq DUAL_NEWTON_VERIFIED n/COMPLETE
    for d in q n;do (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256);done
    cmp q/ramses_final3d n/ramses_final3d
    sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml | cmp - n/effective.nml
    for level in {8..14};do test "$(realpath q/ic$level)" = "$(realpath n/ic$level)";done
    sha256sum {q,n}/{full.sha256,artifacts.sha256,effective.nml} >> inputs.sha256
else
    [[ $2 == test ]]
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mode=$2
if [[ $mode == pilot_fields ]];then mode=reference;fi
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_common_increment.py "$mode" > summary.json
/home/kjhan/miniconda3/bin/python -IsB - "$mode" <<'PYTHON'
import json,sys
with open("summary.json") as stream:
    result=json.load(stream)
mode=sys.argv[1]
if mode=="test":
    assert result=={"control":True}
else:
    other,label={"reference":("l","lcdm"),"pair":("l","lcdm"),"newton":("n","baryonic_newton")}[mode]
    for b in ("q",other):
        assert result[b]["tagged"]>0 and abs(result[b]["aexp"]-.01007596192292711)<1e-12
    for s in ("1","4","16"):
        for k in ("1","3","6"):
            for field in (["increments_ms2","increments_kms"] if mode=="reference" else ["increments_ms2"]):
                row=result[field][s][k]
                assert abs(row["cosine"])<=1+1e-12
                assert row["pairs"]>0 and row["reference"]==label and row["reference_rms"]>0
PYTHON
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt mode.txt inputs.sha256 summary.json > artifacts.sha256
echo COMMON_INCREMENT_VERIFIED > COMPLETE
