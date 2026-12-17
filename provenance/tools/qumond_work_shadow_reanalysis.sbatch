#!/bin/bash
#SBATCH --job-name=rar-q-shadow-reanalysis
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_shadow_reanalysis_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_shadow_reanalysis_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?full committed revision}
old=$base/runs/qumond_transport_work_shadow_1767969
runner=provenance/tools/qumond_work_shadow_reanalysis.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
test -f "$old/FAILED"
(cd "$old" && sha256sum -c --status inputs.sha256)
root=$base/analysis/qumond_work_shadow_reanalysis_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf 'Read-only audit of failed job 1767969; no simulation snapshots or backups. The native failure remains a failure.\n' > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/qumond_transport_work_shadow.py tests/test_qumond_transport_work_shadow.py | tar xf -
sha256sum "$old"/rank_*.log "$old/native_exit.txt" "$old/timing.txt" "$old/inputs.sha256" > original_logs.sha256
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/qumond_transport_work_shadow.py tests/test_qumond_transport_work_shadow.py original_logs.sha256 > inputs.sha256
py=/home/kjhan/miniconda3/bin/python3
"$py" -m unittest discover -s tests -p test_qumond_transport_work_shadow.py -v > test.log 2>&1
start=$("$py" - "$old/prior_path.txt" <<'PY'
import json,sys
from pathlib import Path
prior=Path(Path(sys.argv[1]).read_text().strip())
d=json.loads((prior/'summary.json').read_text())
print(d['final_coarse_step'] if 'final_coarse_step' in d else d['steps'])
PY
)
"$py" provenance/tools/qumond_transport_work_shadow.py "$old" replay "$(cat "$old/native_exit.txt")" "$start" 64 > summary.json
"$py" - <<'PY'
import json
s=json.load(open('summary.json'))
assert s['status']=='native_negative_energy_reproduced' and s['native_exit_code'] != 0
assert s['mpi_abort_observed'] and s['scheduler_cancellations']
assert any(r['negative_flux'] for r in s['steps'])
PY
sha256sum -c --status original_logs.sha256 inputs.sha256
sha256sum inputs.sha256 test.log summary.json > results.sha256
echo WORK_SHADOW_REANALYSIS_MEASURED_FAILURE > COMPLETE
