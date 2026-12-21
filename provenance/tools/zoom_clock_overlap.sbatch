#!/bin/bash
#SBATCH --job-name=rar-clock-overlap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_clock_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_clock_overlap_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ref=$base/analysis/peak_clock_replay_1790754
sample=$base/analysis/zoom_outlook_1805127
rev=${1:?source revision}
out=$base/analysis/zoom_clock_overlap_${SLURM_JOB_ID:?}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_clock_overlap.sbatch")
(cd "$ref" && sha256sum --strict --status -c artifacts.sha256 && grep '  clock.log$' inputs.sha256 | sha256sum --strict --status -c -)
(cd "$sample" && sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
l=$base/runs/peak_qpp_p3_z71_l_1793735/effective.nml
sha256sum "$ref/clock.log" "$sample"/{forecast.json,peak_qpp_p3_z71_q_1793734.csv,peak_split_1796620.csv} "$l" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB - "$ref" "$sample" "$l" <<'PY' >result.json
import csv
import json
from pathlib import Path
import re
import sys

ref, sample, deck = map(Path,sys.argv[1:])
times = re.findall(r'RAR_GLOBAL_INVENTORY_V1\s*after_native_birth\s+(\d+)\s+(\S+)',(ref/"clock.log").read_text())
assert [int(i) for i,_ in times] == list(range(621))
a = [float(v) for _,v in times]
forecast = json.loads((sample/'forecast.json').read_text())
target = float(re.search(r'(?m)^\s*aout\s*=\s*(\S+)',deck.read_text())[1])
assert abs(a[319]/target-1) < 1.e-12
results = []
for run in forecast:
    if run['target_step'] is None:
        continue
    with (sample/(run['run']+'.csv')).open() as f:
        rows = list(csv.DictReader(f))
    steps = [int(r['step']) for r in rows]
    assert steps == list(range(160,run['last_complete']['step']+1))
    assert abs(run['restart_a']/a[159]-1) < 1.e-12
    deviations = [float(r['a'])/a[i]-1 for i,r in zip(steps,rows)]
    n = max(range(len(deviations)),key=lambda i:abs(deviations[i]))
    results.append(dict(run=run['run'],first_update=steps[0]+1,last_update=steps[-1]+1,
                        measured=len(rows),largest_abs_fractional_difference=abs(deviations[n]),
                        update_at_largest=steps[n]+1,latest_measured_a=float(rows[-1]['a']),
                        latest_reference_a=a[steps[-1]],target_update=run['target_step'],
                        reference_target_a=a[run['target_step']-1]))
print(json.dumps(dict(lcdm_scheduled_a=target,reference_step320_a=a[319],comparisons=results),indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum result.json inputs.sha256 revision.txt job.sbatch >artifacts.sha256
echo COMPLETE >COMPLETE
