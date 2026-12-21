#!/bin/bash
#SBATCH --job-name=rar-ellipsoid-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_pair_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_ellipsoid_pair.sbatch)
out=$base/analysis/peak_ellipsoid_pair_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read pre-hydro force samples. No simulation, snapshots or backups. 256 MiB allowance." >policy.txt
show tools/peak_ellipsoid_pair.py >task.py
show tools/peak_ellipsoid_sample.py >sample.py
for f in lcdm_g434_trace_density lcdm_g434_displaced;do show tools/$f.py >"$f.py";done
show peak_ellipsoid_plan_2026-12-21.md >plan.md
sha256sum job.sbatch revision.txt policy.txt plan.md *.py >inputs.sha256
ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_l_lXHeuyEZ l
grep -Fxq 1800449 l/jobid.txt
grep -Fxq eb394d3de8dfaa1e6023d7c65cd1b5dab386b81f l/revision.txt
ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_q_pJ5YQh2Z q
grep -Fxq 1800450 q/jobid.txt
grep -Fxq eb394d3de8dfaa1e6023d7c65cd1b5dab386b81f q/revision.txt
ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_n_sMjQF80t n
grep -Fxq 1800460 n/jobid.txt
grep -Fxq 5820ec6f9d398d9d5d17f62801f0b8c8de403aa9 n/revision.txt
for b in q n l;do
    (cd "$b"
     if [[ $b == n ]];then
        # Only the identified footer failure of 1800460 is eligible.
        grep -Fxq 1800460 jobid.txt
        grep -Fxq 44 FAILED
        grep -Fxq 47 "$base/analysis/peak_ellipsoid_pair_1800598/FAILED"
        grep -Fxq 'grep -Fxq "TIER_STEP_VERIFIED $model" "$root/COMPLETE"' job.sbatch
     else
        test ! -e FAILED
     fi
     grep -Fxq "TIER_STEP_VERIFIED $b" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 logs.sha256
     cmp runner.sh <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_tier_first.sh"))
    cmp sample.py "$b/sample.py"
    sha256sum "$b"/{artifacts,logs}.sha256 "$b"/ic13/ic_refmap "$b"/ic14/ic_deltab >>inputs.sha256
done
# 1800460 finished its MPI step and internal checks. Replay the checks against
# the unchanged files because the old batch footer expected the input label q.
py=/home/kjhan/miniconda3/bin/python
(cd n
 grep -Fxq "TIER_STEP_VERIFIED n" COMPLETE
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_tier_first_n.sbatch")
 sha256sum --strict --status -c inputs.sha256
 git -C "$repo" show "$(cat revision.txt):provenance/tools/astra_check_cooling_logs.sh" |bash -s -- . 16
 "$py" -sB peak_dual_mask.py registered newton >"$out/replayed.json"
 cmp "$out/replayed.json" summary.json
 "$py" -sB peak_tier_audit.py post q >"$out/replayed_control.json"
 "$py" -IB - "$out/replayed_control.json" <<'PY'
import json,sys
from pathlib import Path
data=json.loads(Path(sys.argv[1]).read_text())
assert data["model"]=="q"
data["model"]="n"
assert data==json.loads(Path("checked.json").read_text())
PY
 sha256sum --strict --status -c artifacts.sha256 logs.sha256)
cmp q/ramses_final3d n/ramses_final3d
sed 's/^ use_mond=\.true\.$/ use_mond=.false./' q/effective.nml |cmp n/effective.nml -
for item in ic{8..14} ssp;do test q/"$item" -ef n/"$item";done
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json replayed*.json >artifacts.sha256
echo INITIAL_FORCE_PAIR_VERIFIED >COMPLETE
