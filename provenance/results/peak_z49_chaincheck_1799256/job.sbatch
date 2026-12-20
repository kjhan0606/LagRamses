#!/bin/bash
#SBATCH --job-name=rar-z49-chaincheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z49_chaincheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z49_chaincheck_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_z49_chaincheck.sbatch")
out=$base/analysis/peak_z49_chaincheck_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
for f in peak_z49_chain.py peak_z49_leg.py peak_q320_route.py peak_zoom_l49.sbatch peak_qpp_compare.sbatch;do
    git -C "$repo" show "$rev:provenance/tools/$f" >"$f"
done
for f in *.sbatch;do bash -n "$f";done
pilot=$base/analysis/peak_calibrated_segment_compare_pilot_1782544
for name in peak_calibrated_segment_compare peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" | cmp - "$pilot/$name.py"
done
prior=$base/runs/peak_calibrated_lsegment_1798653
sed -e 's/^  nstepmax=320$/  nstepmax=621/' -e 's/^  aout=.*/  aout=0.02000715729523397/' "$prior/effective.nml" > candidate.nml
echo "ef6e9c985fca7161b85f8d939120ff5a35b1eab852898e115a7fe01215e2bb5c  candidate.nml" | sha256sum --strict --status -c -
sha256sum *.sbatch *.py revision.txt candidate.nml "$prior/approved.sha256" "$base"/runs/peak_z49_leg_179920{6,7,8,9}/approved.sha256 >inputs.sha256
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB peak_z49_chain.py preflight >summary.json
"$py" -sB - <<'PY' >checks.txt
from peak_z49_chain import *
r = json.loads(Path("summary.json").read_text())
assert r["preflight"] and [v["step"] for v in r["verified"]] == [160]
assert r["planned"] == [1799206,1799207,1799208,1799209]
clock = json.loads((PLAN / "clock.json").read_text())
prior = RUNS / "peak_calibrated_segment_1789254"
for site, step in (("q_PP",160), ("l_PP",320)):
    try:
        boundary(prior,site,2,step,clock)
    except AssertionError:
        print("Rejected",site,step)
    else:
        raise RuntimeError("Accepted mismatched checkpoint")
assert not (RUNS / "peak_split_1796621/COMPLETE").exists()
try:
    verify_route(False)
except FileNotFoundError as exc:
    assert Path(exc.filename).name == "COMPLETE"
    print("Rejected incomplete route",exc.filename)
else:
    raise RuntimeError("Unexpected certified output")
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 checks.txt summary.json candidate.nml > artifacts.sha256
echo Z49_CHAINCHECK_VERIFIED > COMPLETE
