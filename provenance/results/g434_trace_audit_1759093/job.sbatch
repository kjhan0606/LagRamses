#!/bin/bash
#SBATCH --job-name=rar-audit12
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_trace_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_trace_audit_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/g434_trace_audit_$SLURM_JOB_ID
p=$base/runs/lcdm_g434_trace12_1755487
cmp "$0" <(git show "$1:provenance/tools/g434_trace_audit.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/g434_trace_audit.py" > audit.py
git -C "$repo" show "$1:provenance/results/g434_negative12_1755425/negatives.txt" > original.txt
py=/home/kjhan/miniconda3/bin/python
if [[ "$2" == test ]];then
    "$py" -EB audit.py > tests.txt
    sha256sum job.sbatch revision.txt audit.py original.txt tests.txt > artifacts.sha256
    echo SYNTHETIC_ONLY > COMPLETE
    exit 0
fi
test "$2" = 1755500
grep -Fxq "job=$2" "$p/revision.txt"
grep -Fxq 'runner=55630c28d9e5d32996c4ea5fe5b94fed7e6f80c5' "$p/revision.txt"
grep -Fxq DIAGNOSTIC_ONLY "$p/TRACE_SAVED"
(cd "$p/zoom"; sha256sum -c --status inputs.sha256; sha256sum -c --status raw.sha256)
cp "$p/zoom/raw.sha256" parent.sha256
"$py" -EB audit.py "$p/zoom" > tests.txt
(cd "$p/zoom"; sha256sum -c --status "$root/parent.sha256")
sha256sum job.sbatch revision.txt audit.py original.txt tests.txt parent.sha256 cells.csv summary.json > artifacts.sha256
echo DIAGNOSTIC_ONLY > COMPLETE
