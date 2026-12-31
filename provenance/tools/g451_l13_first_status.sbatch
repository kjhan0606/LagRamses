#!/bin/bash
#SBATCH --job-name=rar-g451-l13-status
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_status_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_status_%j.err
set -Eeuo pipefail
umask 077
export TZ=Asia/Seoul GIT_TERMINAL_PROMPT=0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ref=refs/heads/codex/g451-first-output
rev=$1 first=$2
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ && $first =~ ^[1-9][0-9]*$ ]]
test "$(git -C "$repo" remote get-url origin)" = git@github.com:kjhan0606/LagRamses.git
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_l13_first_status.sbatch")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_l13_status_$SLURM_JOB_ID
run=$base/runs/g451_first_q_$first
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt

sacct -X --parsable2 --jobs="$first" --format=JobIDRaw,JobName%80,State%35,Start,End,ExitCode,ElapsedRaw >accounting.psv
/usr/bin/python3 -I - "$first" "$run" <<'PY' >l13-status.json
import csv
from datetime import datetime
import json
from pathlib import Path
import subprocess
import sys

job, directory = sys.argv[1:]
run = Path(directory)
with open('accounting.psv') as stream:
    rows = list(csv.DictReader(stream, delimiter='|'))
if (len(rows) != 1 or rows[0]['JobIDRaw'] != job
        or rows[0]['JobName'] != 'rar-g451-l13-first-q-init-only'):
    raise ValueError('Slurm accounting did not identify the G451 L13 QUMOND first step')

row = rows[0]
state = row['State'].split()[0]

def slurm_time(key):
    try:
        return datetime.fromisoformat(row[key]).astimezone().isoformat()
    except ValueError:
        return None

result = dict(group=451, initial_level=13, model='QUMOND', stage='first_hydro_step',
              job_id=job, state=state, started_at=slurm_time('Start') if state != 'PENDING' else None,
              ended_at=slurm_time('End'), elapsed_seconds=int(row['ElapsedRaw']),
              exit_code=row['ExitCode'], verified=False)
if state == 'COMPLETED':
    if (row['ExitCode'] != '0:0' or (run / 'FAILED').exists()
            or (run / 'COMPLETE').read_text().strip() != 'G451_INITIAL_STEP_VERIFIED q'):
        raise ValueError('The completed job is missing its first-step verification')
    subprocess.run(['sha256sum', '--strict', '--status', '-c', 'artifacts.sha256', 'logs.sha256'],
                   cwd=run, check=True)
    summary = json.loads((run / 'summary.json').read_text())
    if (summary['model'] != 'q' or summary['finest_ic_level'] != 13
            or any(path.name.startswith(('output_', 'backup_')) for path in run.iterdir())):
        raise ValueError('The completed run differs from the L13 first-step output policy')
    result.update(verified=True, final_redshift=1 / summary['final_aexp'] - 1,
                  relative_baryon_mass_change=summary['relative_baryon_mass_change'],
                  stars=summary['final_stars'], sinks=summary['final_sinks'], snapshots=0, backups=0)
print(json.dumps(result, indent=2, allow_nan=False))
PY

git_repo(){ git -C "$repo" "$@"; }
parent=$(git_repo ls-remote --exit-code origin "$ref" | cut -f1)
[[ $parent =~ ^[0-9a-f]{40}$ ]]
if ! git_repo cat-file -e "$parent^{commit}"; then
    git_repo fetch --no-tags --no-write-fetch-head origin "$ref"
fi
if git_repo show "$parent:l13-status.json" >previous.json 2>/dev/null && cmp -s previous.json l13-status.json; then
    commit=$parent
else
    # A separate index preserves the science result on this branch and the live checkout.
    export GIT_INDEX_FILE="$out/publish.index"
    git_repo read-tree "$parent"
    blob=$(git_repo hash-object -w "$out/l13-status.json")
    git_repo update-index --add --cacheinfo "100644,$blob,l13-status.json"
    tree=$(git_repo write-tree)
    commit=$(git_repo commit-tree "$tree" -p "$parent" -m "G451 L13 QUMOND first step status")
    git_repo push origin "$commit:$ref"
fi
echo "$commit" >published.txt
sha256sum job.sbatch revision.txt accounting.psv l13-status.json published.txt >artifacts.sha256
echo G451_L13_QUMOND_STATUS_PUBLISHED >COMPLETE
