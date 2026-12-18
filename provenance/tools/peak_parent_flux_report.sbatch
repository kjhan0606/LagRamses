#!/bin/bash
#SBATCH --job-name=rar-flux-report
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_flux_report_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_flux_report_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_flux_report.sbatch")
src=$base/runs/peak_parent_flux_replay_b1774224
(cd "$src";grep -Fxq "$2" jobid.txt;grep -Fxq HLLC_LOGS_CAPTURED CAPTURED;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/analysis/peak_parent_flux_report_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src"/{jobid.txt,hydro_exit.txt,events.txt,effective.nml} .
test "$(cat hydro_exit.txt)" -ne 0
grep -q 'nonpositive raw evolving gas internal energy' events.txt
grep '^RAR_QUMOND_FLUX' "$src/rank_12.log" > rank_12.log
git -C "$repo" show "$rev:provenance/tools/peak_parent_flux.py" > flux.py
git -C "$repo" show "$rev:provenance/results/peak_parent_hllc_trace_1773676/events.txt" > original.txt
sha256sum job.sbatch revision.txt rank_12.log flux.py original.txt "$src/artifacts.sha256" > inputs.sha256
/home/kjhan/miniconda3/bin/python -B flux.py replay > flux.json
/home/kjhan/miniconda3/bin/python -B - <<'PY'
import json, math
def events(name):
    return [s.split() for s in open(name) if s.startswith('RAR_QUMOND_HLLC_CELL_V1')]
prior = events('original.txt')
current = events('events.txt')
assert len(prior)==len(current)==2
for old,new in zip(prior,current):
    assert old[:6]==new[:6] and len(old)==len(new)
    assert all(math.isclose(float(x),float(y),rel_tol=1e-8) for x,y in zip(old[6:],new[6:]))
last = json.load(open('flux.json'))[-1]
assert last['step']==310 and last['actual']<0
for key,i in [('initial',8),('actual',9)]:
    assert math.isclose(last[key],float(prior[0][i]),rel_tol=1e-8)
print(last)
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt jobid.txt hydro_exit.txt events.txt effective.nml rank_12.log flux.py original.txt inputs.sha256 flux.json > artifacts.sha256
echo FLUX_EVENT_VERIFIED > COMPLETE
