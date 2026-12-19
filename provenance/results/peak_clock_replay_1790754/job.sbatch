#!/bin/bash
#SBATCH --job-name=rar-clock-replay
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_clock_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_clock_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_clock_replay.sbatch")
out=$base/analysis/peak_clock_replay_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
prior=$base/runs/peak_dual_segment_1777535
parent=$base/runs/peak_reference_epoch_1781089
(cd "$prior";grep -Fxq DUAL_L14_SEGMENT_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 full.sha256
 grep -E '  (resume.json|series.json|check_qumond_cosmo_step.py|check_grafic_zoom_reader.py)$' inputs.sha256 |sha256sum --strict --status -c -)
(cd "$parent";grep -Fxq 'REFERENCE_EPOCH_VERIFIED q' COMPLETE
 grep -E '  (summary.json|rank_0.log)$' artifacts.sha256|sha256sum --strict --status -c -)
for item in check_qumond_cosmo_step.py check_grafic_zoom_reader.py resume.json series.json rank_0.log output_00002;do
    ln -s "$prior/$item" .
done
ln -s "$parent/rank_0.log" clock.log
cp "$parent/summary.json" clock.json
for name in peak_dual_series peak_dual_segment;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
    cmp "$name.py" <(git -C "$repo" show "bef4d6ce61f190be113a4f08f130d8b6c11ff272:provenance/tools/$name.py")
done
cp "$base/runs/peak_qpp_lsegment_1790736/effective.nml" scheduled.nml
echo '733d31236b1a3986192943c1fef3b69c14bb305d1e6aa675677077c2c7d9d626  scheduled.nml'|sha256sum --strict --status -c -
sha256sum job.sbatch revision.txt *.py rank_0.log clock.log clock.json scheduled.nml series.json resume.json \
    "$prior"/{summary.json,artifacts.sha256,full.sha256} "$parent/artifacts.sha256" >inputs.sha256
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB peak_dual_segment.py >replay.json
cmp replay.json "$prior/summary.json"
"$py" -IsB - >summary.json <<'PY'
import re,json,math
from pathlib import Path
log=Path("clock.log").read_text()
full=json.loads(Path("clock.json").read_text())
zoom=json.loads(Path("replay.json").read_text())
ts=re.findall(r'RAR_GLOBAL_INVENTORY_V1\s*after_native_birth\s+(\d+)\s+(\S+)',log)
assert [int(t) for t,a in ts]==list(range(full["steps"])) and len(ts)==621
a=[.01]+[float(x) for i,x in ts]
assert all(y>x for x,y in zip(a,a[1:]))
assert math.isclose(a[-1],full["aexp"],rel_tol=1.e-12)
assert len(zoom["epochs"])==153 and zoom["checkpoint_step"]==160
err=max(abs(t/a[i]-1) for i,t in enumerate(zoom["epochs"],9))
assert err<1.e-11 and math.isclose(a[160],zoom["aexp"],rel_tol=1.e-11)
target=float(re.findall(r"(?m)^\s*aout=(\S+)",Path("scheduled.nml").read_text())[0])
assert math.isclose(a[320],target,rel_tol=1.e-11)
assert a[620]<.02<=a[621]
print(json.dumps(dict(replay_step=160,matched_epochs=153,max_relative_error=err,
    clock_steps=len(ts),scale_factors={k:a[k] for k in (8,160,320,480,619,620,621)},
    checkpoint_bytes=zoom["checkpoint"]["bytes"],median_step_s=zoom["median_seconds"],
    scheduled=target),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json scheduled.nml replay.json clock.json >artifacts.sha256
echo CLOCK_REPLAY_VERIFIED >COMPLETE
