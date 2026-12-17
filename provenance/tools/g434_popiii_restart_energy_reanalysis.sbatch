#!/bin/bash
#SBATCH --job-name=rar-p3-restart-analysis
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_energy_reanalysis_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_energy_reanalysis_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_energy_reanalysis.sbatch")
old=$base/runs/g434_popiii_restart_energy_experiment_1767126
(cd "$old"; grep -Fxq RAR_POPIII_RESTART_ENERGY_EXPERIMENT_RECORDED_NOT_A_PASS COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$old"; sha256sum --strict --status -c inputs.sha256 checkpoint.sha256)
a=$old/continuous/output_00002/data_00002.h5
b=$old/resume/output_00002/data_00002.h5
test -s "$a" && test -s "$b"
out=$base/runs/g434_popiii_restart_energy_reanalysis_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_compare.py" > compare.py
printf '%s\n' 'Analysis only: read existing two final fixture checkpoints and logs; no new snapshots or backups.' > output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt compare.py "$a" "$b" "$old"/{continuous,resume}/run.log > inputs.sha256
/home/kjhan/miniconda3/bin/python -EB compare.py "$a" "$b" > comparison.json
/home/kjhan/miniconda3/bin/python - "$old" <<'PY' > feedback_summary.json
from pathlib import Path
import json,sys
root=Path(sys.argv[1]);out={}
for leg in ('continuous','resume'):
 lines=(root/leg/'run.log').read_text().splitlines();rows=[]
 if leg=='continuous':
  start=next(i for i,line in enumerate(lines) if 'HDF5 output: output_00001/' in line)
  lines=lines[start:]
 for i,line in enumerate(lines):
  if 'RAR_POPIII_V1' in line:
   age=[float(x.replace('D','E')) for x in lines[i+1].split()]
   vals=[float(x.replace('D','E')) for x in lines[i+2].split()]
   rows.append((age,vals))
 out[leg]={'interval':'after output_00001','calls':len(rows),'positive_return_calls':sum(r[1][1]>0 for r in rows),
           'returned_mass_sum':sum(r[1][1] for r in rows),'energy_sum':sum(r[1][2] for r in rows)}
print(json.dumps(out,indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 comparison.json feedback_summary.json > artifacts.sha256
printf '%s\n' 'RESTART_ENERGY_FIXTURE_COMPARISON_REPORTED_NOT_A_PASS' > COMPLETE
