#!/bin/bash
#SBATCH --job-name=rar-z9-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_budget_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
n=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $n == 1400 || $n == 1448 ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_budget.sbatch)
out=$base/analysis/peak_z9_budget_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
echo "Read $n transport intervals from completed steps. No snapshots or backups. 1 GiB limit." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
show tools/peak_z9_budget.py >task.py
ln -s "$base/runs/peak_parent_z9_1790857" failed
ln -s "$base/runs/peak_z9_wide_parent9_82MvtRxJ" replay
test -f failed/FAILED && test ! -e failed/COMPLETE || exit 1
grep -Fxq 1795165 replay/jobid.txt
grep -Fxq 26dbffe2848686cdc0557f095e95118d4e11593f replay/revision.txt
cmp failed/effective.nml replay/effective.nml
cmp failed/selection.json replay/selection.json
test failed/ic8 -ef replay/ic8
for d in failed replay;do (cd "$d";sha256sum --strict --status -c inputs.sha256 staged.sha256);done
show results/peak_z9_log_1795130/sources.sha256 >reference.sha256
(cd failed;sha256sum --strict --status -c "$out/reference.sha256")
if [[ $n == 1448 ]];then
    (cd replay;grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE
     sha256sum --strict --status -c artifacts.sha256 logs.sha256)
fi
sha256sum revision.txt job.sbatch policy.txt task.py reference.sha256 {failed,replay}/inputs.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$n" >budget.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch policy.txt record_hashes.json budget.json >artifacts.sha256
echo "Z9_BUDGET_CHECKED $n" >COMPLETE
