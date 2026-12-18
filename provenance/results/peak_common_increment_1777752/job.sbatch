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
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_common_increment.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
echo "$2" > mode.txt
for p in peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
sha256sum *.py > inputs.sha256
if [[ $2 == pair ]];then
    ln -s "$base/runs/peak_dual_series_1776625" q
    ln -s "$base/runs/peak_zoom_lepoch_1776871" l
    grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
    grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l/COMPLETE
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
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_common_increment.py "$2" > summary.json
/home/kjhan/miniconda3/bin/python -IsB - "$2" <<'PYTHON'
import json,sys
with open("summary.json") as stream:
    result=json.load(stream)
mode=sys.argv[1]
if mode=="test":
    assert result=={"control":True}
else:
    other,label={"pair":("l","lcdm"),"newton":("n","baryonic_newton")}[mode]
    for b in ("q",other):
        assert result[b]["tagged"]>0 and abs(result[b]["aexp"]-.01007596192292711)<1e-12
    for s in ("1","4","16"):
        for k in ("1","3","6"):
            row=result["increments_ms2"][s][k]
            assert row["pairs"]>0 and row["reference"]==label and row["reference_rms"]>0
PYTHON
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt mode.txt inputs.sha256 summary.json > artifacts.sha256
echo COMMON_INCREMENT_VERIFIED > COMPLETE
