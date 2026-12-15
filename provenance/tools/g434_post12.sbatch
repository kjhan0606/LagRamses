#!/bin/bash
#SBATCH --job-name=rar-g434-post12
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_post12_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_post12_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
root=/gpfs/kjhan/RAR_QUMOND/analysis/g434_post12_$SLURM_JOB_ID
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/g434_post12.sbatch")
p=/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_twelve_from_1752802
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
grep -Fxq '9ca27de368aa28e195bbf0e9b3b37b29804c5b37 1753530' "$p/revision.txt"
(cd "$p/zoom"
 sha256sum -c --status raw.sha256
 sha256sum -c --status inputs.sha256
 sha256sum -c --status matched.sha256)
cp "$p"/zoom/{raw.sha256,inputs.sha256,run.log,effective.nml,reference.json} .
sha256sum -c --status raw.sha256
git -C "$repo" archive "$1" 'provenance/tools/*.py' provenance/results/{lcdm_g434_twelve_1753530/effective.nml,lcdm_g434_stellar_start_1752802/zoom/audit.json} |tar -x
cmp effective.nml provenance/results/lcdm_g434_twelve_1753530/effective.nml
echo '0cfc926338088f2e845d83e4ff0e09c9e5602825fa8ad08e77002611edcc112f  reference.json' |sha256sum -c --status
/home/kjhan/miniconda3/bin/python -EB - <<'PY'
import json,sys
from pathlib import Path
sys.path.insert(0,"provenance/tools")
from lcdm_g434_stellar_history import history,thermal_difference
log=Path("run.log").read_text()
report=history(log,json.loads(Path("reference.json").read_text()),12,allow_l13=True)
ref=json.loads(Path("provenance/results/lcdm_g434_stellar_start_1752802/zoom/audit.json").read_text())
report["thermal_prefix_difference"]=thermal_difference(report["thermal"]["calls"][:48],ref["thermal"]["calls"])
if list(map(list,report["main"][:3]))!=ref["main"]:
    raise ValueError("Prefix changed")
report["level13_calls"]=sum(c["level"]==13 for c in report["thermal"]["calls"])
Path("adaptive.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
PY
sha256sum adaptive.json job.sbatch revision.txt effective.nml reference.json raw.sha256 > results.sha256
echo G434_ADAPTIVE_HISTORY_COMPLETE > COMPLETE
