#!/bin/bash
#SBATCH --job-name=rar-p3-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=01:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_pair.sbatch")
root=$base/analysis/peak_qpp_p3_pair_$SLURM_JOB_ID
mkdir "$root"; cd "$root"
trap 'echo "Failure at $LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read existing checkpoints. No snapshots or backups. Limit reports to 128 MiB." > policy.txt
for name in peak_qpp_p3_pair peak_calibrated_segment_compare peak_common_increment peak_triple_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
"$py" -sB peak_qpp_p3_pair.py > test.json
case "$2" in
    test)
        q=$base/runs/peak_calibrated_segment_1782466
        l=$base/runs/peak_qpp_restart_1791636
        grep -Fxq QPP_LCDM_RESTART_EVOLVED "$l/COMPLETE"
        grep -Fxq REFERENCE_DUAL_L14_SEGMENT_VERIFIED "$q/COMPLETE"
        for name in peak_dual_segment peak_dual_series peak_qpp_restart;do
            git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
        done
        cp "$q"/check_{qumond_cosmo_step,grafic_zoom_reader}.py .
        sha256sum job.sbatch revision.txt *.py "$l"/{artifacts,full}.sha256 "$q"/{artifacts,full}.sha256 > inputs.sha256
        (cd "$q";sha256sum --strict --status -c artifacts.sha256 full.sha256
         "$py" -sB "$root/peak_dual_segment.py" > "$root/q.json"
         cmp "$root/q.json" summary.json)
        (cd "$l";sha256sum --strict --status -c artifacts.sha256 full.sha256
         for branch in continuous split;do
             (cd "$branch"
              "$py" -IsB "$root/peak_qpp_restart.py" "$branch" > "$root/$branch.json"
              cmp "$root/$branch.json" summary.json)
         done)
        echo '{"reproduced":[1782466,1791636],"scope":"previous restart readers and analytic fields"}' > summary.json
        marker=QPP_P3_PAIR_TESTED ;;
    z84)
        q=$base/runs/peak_qpp_p3_z84_q_1793478
        l=$base/runs/peak_qpp_p3_z84_l_1793479
        for m in q l;do
            (cd "${!m}"
             grep -Fxq "QPP_P3_Z84_VERIFIED $m" COMPLETE
             grep -Fxq 155509fb6fec8b7b44132a34e6c0fb87b1c8ce6e revision.txt
             sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256
             if [[ $m == q ]];then prior=1793174;else prior=1793175;fi
             parent="$base/runs/peak_qpp_p3_epoch_${m}_$prior"
             for f in data_00001.h5 info_00001.txt;do test "output_00001/$f" -ef "$parent/output_00001/$f";done
             (cd "$parent";sha256sum --strict --status -c full.sha256))
        done
        sha256sum job.sbatch revision.txt *.py "$l"/{artifacts,full}.sha256 "$q"/{artifacts,full}.sha256 > inputs.sha256
        "$py" -sB peak_qpp_p3_pair.py "$q" "$l" > summary.json
        marker=QPP_P3_PAIR_MEASURED ;;
    z71|z71_half)
        if [[ $2 == z71_half ]];then
            test "$3" = 1793734
            test "$4" != 1793735
            git -C "$repo" show "$rev:provenance/tools/peak_qpp_half_check.sh" >half_check.sh
            sha256sum half_check.sh >half_check.sha256
        fi
        [[ $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
        q=$base/runs/peak_qpp_p3_z71_q_$3
        l=$base/runs/peak_qpp_p3_z71_l_$4
        early=$base/analysis/peak_qpp_p3_pair_1793486
        (cd "$early"
         grep -Fxq QPP_P3_PAIR_MEASURED COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        for m in q l;do
            (cd "${!m}"
             if [[ $2 == z71_half && $m == l ]];then
                 bash "$root/half_check.sh" "$rev"
             else
                 grep -Fxq "QPP_P3_Z71_VERIFIED $m" COMPLETE
                 grep -Fxq 9ac04683a10ace14c1d4c8fbdc33d258a7bbb1b2 revision.txt
             fi
             sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256
             if [[ $m == q ]];then prior=1793478;else prior=1793479;fi
             parent="$base/runs/peak_qpp_p3_z84_${m}_$prior"
             for f in data_00002.h5 info_00002.txt;do test "output_00002/$f" -ef "$parent/output_00002/$f";done
             cmp initial_stellar.json "$parent/stellar.json"
             (cd "$parent";sha256sum --strict --status -c artifacts.sha256 full.sha256))
        done
        sha256sum job.sbatch revision.txt *.py "$l"/{artifacts,full}.sha256 "$q"/{artifacts,full}.sha256 "$early"/artifacts.sha256 > inputs.sha256
        "$py" -sB peak_qpp_p3_pair.py "$q" "$l" 2 > summary.json
        "$py" -IsB - "$early" <<'PYTHON'
import json,sys
from pathlib import Path
earlier = json.loads((Path(sys.argv[1])/"summary.json").read_text())
later = json.loads(Path("summary.json").read_text())
assert earlier["a"][1] == later["a"][0]
for field in ("velocity","gravity"):
    assert earlier[field]["units"] == later[field]["units"]
    for a,b in zip(earlier[field]["grids"][2:],later[field]["grids"][:2]):
        # Same epoch and grid. Paths to the linked data may use different names.
        for k in ("aexp","dx_kpc","tagged","origin"):
            assert a[k]==b[k], k
PYTHON
        marker=QPP_P3_Z71_PAIR_MEASURED
        if [[ $2 == z71_half ]];then
            cat half_check.sha256 >>inputs.sha256
            marker=QPP_P3_Z71_HALF_PAIR_MEASURED
        fi ;;
    *) exit 2 ;;
esac
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 *.json > artifacts.sha256
echo "$marker" > COMPLETE
