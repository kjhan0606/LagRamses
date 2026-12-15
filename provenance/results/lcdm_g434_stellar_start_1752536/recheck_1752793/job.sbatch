#!/bin/bash
#SBATCH --job-name=rar-check-434
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_start_recheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_start_recheck_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
p=$base/runs/lcdm_g434_stellar_start_1752536/zoom
root=$base/runs/g434_start_recheck_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_start_recheck.sbatch")
(cd "$p"
 echo 'c8c5abe4d03166fa21617b142eb797ebd6f5ddcc8ec2a256e9f7d59f5a6e8246  inputs.sha256' |sha256sum -c --status
 sha256sum -c --status inputs.sha256
 test -z "$(find . -type d \( -name 'output_*' -o -name 'backup_*' \))")
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
cp "$p"/{run.log,effective.nml} .
echo 'c35945449303faa38e9d85cb4b28d8d8673497ca109fe513f76d42967e51dae7  run.log'|sha256sum -c --status
git -C "$repo" archive "$1" 'provenance/tools/*.py' provenance/results/g434_cool13_1752272/adaptive |tar -x
python=/home/kjhan/miniconda3/bin/python
"$python" -EB provenance/tools/lcdm_g434_stellar_start.py audit
"$python" -EB -c 'import sys,json
from pathlib import Path
sys.path.insert(0,"provenance/tools")
from lcdm_g434_stellar_history import history
print(json.dumps(history(Path("run.log").read_text(),json.loads(Path("audit.json").read_text()),1),indent=2,allow_nan=False))' > history.json
sha256sum job.sbatch revision.txt effective.nml run.log audit.json history.json > artifacts.sha256
echo G434_STELLAR_START_COMPLETE > COMPLETE
