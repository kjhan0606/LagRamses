#!/bin/bash
#SBATCH --job-name=rar-q-pressure-history
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_history_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision}
producer=${2:?terminal diagnostic job}
[[ $producer =~ ^[0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_pressure_history.sbatch")
source_dir=$base/runs/qumond_pressure_rescue_long_$producer
reference=$base/runs/qumond_pressure_rescue_gate_1768186/rescue
test -d "$source_dir"
test -f "$reference/rank_0.log"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
root=$base/analysis/qumond_pressure_history_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$producer" > producer.txt
git -C "$repo" show "$rev:provenance/tools/qumond_pressure_history.py" > inspect.py
state=$(sacct -X -n -P -j "$producer" --format=State | head -1)
[[ -n $state ]] || state=ACCOUNTING_UNAVAILABLE
printf '%s\n' "$state" > producer_state.txt
printf '%s\n' 'Read existing text logs and identify pressure-rescue events and errors. No simulation steps, snapshots or backups. Maximum analysis files 256 MiB.' \
    "Producer=$producer; state=$state; free_bytes=$free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt producer.txt producer_state.txt inspect.py output_policy.txt \
    "$source_dir/inputs.sha256" "$reference/rank_0.log" > inputs.sha256
mkdir reference_check
(cd reference_check; srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH \
    /home/kjhan/miniconda3/bin/python -B ../inspect.py "$reference" SHORT_RUN > report.txt)
/home/kjhan/miniconda3/bin/python -B - <<'PY'
import json
x=json.load(open('reference_check/summary.json'))
if x['records'] != 3 or x['corrected_cell_events'] != 0 or x['ledger_valid'] is not True:
    raise ValueError('Real three-step reference log does not match the recorded gate')
PY
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B inspect.py "$source_dir" "$state" > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json energy_history.csv report.txt reference_check/* > artifacts.sha256
echo QUMOND_PRESSURE_HISTORY_ANALYZED > COMPLETE
