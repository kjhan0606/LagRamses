#!/bin/bash
#SBATCH --job-name=rar-hllc-trace
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_hllc_trace_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_hllc_trace_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
count=${2:?steps}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_hllc_trace.sbatch")
src=$base/runs/peak_parent_hllc_replay_b1773640
out=$base/analysis/peak_parent_hllc_trace_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
(cd "$src"; grep -Fxq 1773663 jobid.txt; sha256sum -c --strict --status inputs.sha256)
if [[ $count == 311 ]];then
    (cd "$src"; grep -Fxq HLLC_LOGS_CAPTURED CAPTURED; sha256sum -c --strict --status artifacts.sha256)
    cp "$src"/{events.txt,hydro_exit.txt} .
fi
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/peak_parent_hllc_trace.py" > trace.py
for file in "$src"/rank_*.log;do
    head -c "$(stat -c %s "$file")" "$file" > "${file##*/}"
done
sha256sum revision.txt job.sbatch trace.py rank_*.log "$src/inputs.sha256" > inputs.sha256
/home/kjhan/miniconda3/bin/python -sB trace.py "$count" > summary.json
sha256sum -c --strict --status inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 summary.json minima.tsv > artifacts.sha256
if [[ $count == 311 ]]; then sha256sum events.txt hydro_exit.txt >> artifacts.sha256; fi
echo HLLC_TRACE_PARSED > COMPLETE
