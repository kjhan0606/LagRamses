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
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
test "$(git -C "$repo" remote get-url origin)" = git@github.com:kjhan0606/LagRamses.git
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_l13_first_status.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
common=false
live=false
if [[ $2 == common ]]; then
    [[ "$3:$4:$5" =~ ^[1-9][0-9]*:[1-9][0-9]*:[1-9][0-9]*$ ]]
    [[ $# == 5 || ( $# == 6 && $6 == retry ) ]]
    left=$3 right=$4 report=$5
    [[ $left != "$right" && $left != "$report" && $right != "$report" ]]
    common=true
    out=$base/analysis/g451_l13_common_status_$SLURM_JOB_ID
    product=l13-common-status.json
    marker=G451_L13_COMMON_STATUS_PUBLISHED
    subject='G451 L13 first common snapshot status'
elif [[ $2 == start || $2 == timing ]]; then
    [[ "$3:$4" =~ ^[1-9][0-9]*:[1-9][0-9]*$ && $3 != "$4" ]]
    [[ $# == 4 || ( $# == 5 && $2 == timing && $5 == retry ) ]]
    left=$3 right=$4 event=$2
    live=true
    out=$base/analysis/g451_l13_live_status_$SLURM_JOB_ID
    product=l13-$event-status.json
    marker=G451_L13_LIVE_STATUS_PUBLISHED
    subject="G451 L13 production $event status"
else
    [[ $# == 2 && $2 =~ ^[1-9][0-9]*$ ]]
    first=$2
    out=$base/analysis/g451_l13_status_$SLURM_JOB_ID
    product=l13-status.json
    marker=G451_L13_QUMOND_STATUS_PUBLISHED
    subject='G451 L13 QUMOND first step status'
fi
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt

input_code=()
if [[ $common == true ]]; then
    sacct -X --parsable2 --jobs="$left,$right,$report" \
        --format=JobIDRaw,JobName%80,State%35,Start,End,ExitCode,ElapsedRaw >accounting.psv
    for module in g451_l13_common_status g451_l13_history ramses_snapshot_units g451_rotation_extent zoom_paired_ages; do
        show "$module.py" >"$module.py"
        input_code+=("$module.py")
    done
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    env -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH \
        /home/kjhan/miniconda3/bin/python -sB g451_l13_common_status.py \
        "$base" "$left" "$right" "$report" accounting.psv "${@:6}" >"$product"
    limits=$(/usr/bin/python3 -sB - "$product" <<'PYCODE'
import json
import sys

with open(sys.argv[1]) as stream:
    recovery = json.load(stream).get("recovery", {})
if recovery.get("retry_read_only_report"):
    resources = recovery["report_retry_resources"]
    print(resources["memory"], resources["walltime"])
PYCODE
    )
    if [[ -n $limits ]]; then
        read -r memory walltime remainder <<<"$limits"
        [[ -z $remainder ]]
        show g451_l13_report_retry.sh >g451_l13_report_retry.sh
        source g451_l13_report_retry.sh
        retry_first_common_report "$memory" "$walltime"
        /usr/bin/python3 -sB - "$product" <<'PYCODE' >with-retry.json
import json
from pathlib import Path
import sys

status = json.loads(Path(sys.argv[1]).read_text())
status["recovery"]["report_retry"] = json.loads(Path("retry-jobs.json").read_text())
print(json.dumps(status, indent=2, allow_nan=False))
PYCODE
        mv with-retry.json "$product"
        input_code+=(g451_l13_report_retry.sh retry-jobs.json)
    fi
elif [[ $live == true ]]; then
    sacct -X --parsable2 --jobs="$left,$right" \
        --format=JobIDRaw,JobName%80,State%35,Start,End,ExitCode,ElapsedRaw,TimelimitRaw >accounting.psv
    for module in g451_l13_live_status g451_l13_common_status g451_l13_history ramses_snapshot_units \
        g451_budget zoom_checkpoint_outlook; do
        show "$module.py" >"$module.py"
        input_code+=("$module.py")
    done
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    env -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH \
        /home/kjhan/miniconda3/bin/python -sB g451_l13_live_status.py \
        "$base" "$event" "$left" "$right" accounting.psv >"$product"
else
    run=$base/runs/g451_first_q_$first
    sacct -X --parsable2 --jobs="$first" --format=JobIDRaw,JobName%80,State%35,Start,End,ExitCode,ElapsedRaw >accounting.psv
    /usr/bin/python3 -I - "$first" "$run" <<'PYCODE' >"$product"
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
PYCODE
fi

git_repo(){ git -C "$repo" "$@"; }
read_ref(){ git_repo ls-remote --exit-code origin "$ref" | cut -f1; }
# Use an isolated index so concurrent science commits and status updates can coexist.
export GIT_INDEX_FILE="$out/publish.index"
published=
for attempt in 1 2 3; do
    parent=$(read_ref)
    [[ $parent =~ ^[a-f0-9]{40}$ ]]
    if ! git_repo cat-file -e "$parent^{commit}"; then
        git_repo fetch --no-tags --no-write-fetch-head origin "$ref"
    fi
    if git_repo show "$parent:$product" >previous.json 2>/dev/null && cmp -s previous.json "$product"; then
        published=$parent
        break
    fi
    git_repo read-tree "$parent"
    blob=$(git_repo hash-object -w "$out/$product")
    git_repo update-index --add --cacheinfo "100644,$blob,$product"
    tree=$(git_repo write-tree)
    commit=$(git_repo commit-tree "$tree" -p "$parent" -m "$subject")
    if git_repo push origin "$commit:$ref"; then
        published=$commit
        break
    fi
    [[ $(read_ref) != "$parent" ]]
done
[[ $published =~ ^[a-f0-9]{40}$ ]]
echo "$published" >published.txt
if [[ $live == true && $event == timing && $# == 4 ]] &&
   /usr/bin/python3 -sB -c 'import json,sys; raise SystemExit(json.load(open(sys.argv[1]))["status"] != "waiting_for_complete_steps")' "$product"; then
    # A slower startup can need one more short observation.
    retry=(--no-requeue --kill-on-invalid-dep=yes --job-name=rar-g451-l13-timing-retry
           --partition=debug,normal,normal1,normal2 --ntasks=1 --cpus-per-task=2 --mem=1G --time=00:05:00
           --dependency="after:$SLURM_JOB_ID+90" "$out/job.sbatch" "$rev" timing "$left" "$right" retry)
    sbatch --test-only "${retry[@]}" >retry.preflight.txt 2>&1
    submitted=$(sbatch --parsable "${retry[@]}")
    job=${submitted%%;*}
    [[ $job =~ ^[1-9][0-9]*$ ]]
    printf '%s\n' "$job" >retry.job
    input_code+=(retry.preflight.txt retry.job)
fi
sha256sum job.sbatch revision.txt accounting.psv "$product" published.txt "${input_code[@]}" >artifacts.sha256
echo "$marker" >COMPLETE
