#!/bin/bash
#SBATCH --job-name=rar-g434-checkpoint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_checkpoint_request_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_checkpoint_request_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/runs/qumond_g434_sources_1765640
rev=${1:?full committed revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_checkpoint_request.sbatch")
[[ $(id -un) == kjhan ]]
job=$(scontrol show job -o 1765640)
[[ $job == *'UserId=kjhan('* && $job == *'JobState=RUNNING'* && $job == *'StartTime=2026-12-18T22:28:22'* && $job == *'NumTasks=16'* && $job == *'/provenance/tools/qumond_g434_sources.sbatch'* ]]
step=$(scontrol show step 1765640.0)
[[ $step == *'UserId=10396'* && $step == *'StartTime=2026-12-18T22:28:48'* && $step == *'State=RUNNING'* && $step == *'Tasks=16'* && $step == *'Name=bash'* ]]
end=${job#* EndTime=}; end=${end%% *}
remaining=$(( $(date -d "$end" +%s) - $(date +%s) ))
test -f "$root/output_00005/COMPLETE"
test ! -e "$root/output_00006"
! grep -Fq 'SIGNAL 10: Output will be written' "$root/rank_0.log"
for setting in 'noutput=1' 'aout=0.020' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000'; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' "$root/effective.nml")
done
grep -aFq 'SIGNAL 10: Output will be written to disk during next main step.' "$root/ramses_final3d"
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 77309411328
quota=$(/usr/lpp/mmfs/bin/mmlsquota -u kjhan --block-size G scratch)
printf '%s\n' "$quota"
awk '$1=="scratch" && $3=="USR" {found=1; if ($6>0 && $6-$4<76) exit 1} END {if(!found) exit 1}' <<< "$quota"
if ! git -C "$repo" show "$rev:provenance/tools/g434_checkpoint_guard.py" | cmp - "$repo/provenance/tools/g434_checkpoint_guard.py"; then
    echo 'Guard changed after submission; no signal sent.'; exit 0
fi
if ! /home/kjhan/miniconda3/bin/python -B "$repo/provenance/tools/g434_checkpoint_guard.py" "$root/rank_0.log" "$remaining"; then
    echo 'Conservative forecast did not justify a checkpoint; no signal sent.'; exit 0
fi
lock=$base/analysis/g434_usr1_request_1765640
if ! mkdir "$lock"; then echo 'One-shot request already exists; no signal sent.'; exit 0; fi
printf 'job=1765640 step=1765640.0 helper=%s revision=%s remaining_seconds=%s\n' "$SLURM_JOB_ID" "$rev" "$remaining" > "$lock/request.txt"
if scancel --signal=USR1 1765640.0; then
    echo SIGNAL_SENT > "$lock/status.txt"
    echo 'Requested one nonterminating QUMOND checkpoint at the next synchronized coarse boundary. Verify its COMPLETE marker and restart metadata separately.'
else
    echo SIGNAL_FAILED > "$lock/status.txt"
    exit 1
fi
