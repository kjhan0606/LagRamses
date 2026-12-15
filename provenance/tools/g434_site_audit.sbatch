#!/bin/bash
#SBATCH --job-name=rar-site-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_site_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_site_audit_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/g434_site_audit_$SLURM_JOB_ID
p=$base/runs/lcdm_g434_stencil12_1759106
cmp "$0" <(git show "$1:provenance/tools/g434_site_audit.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/g434_trace_audit.py" > audit.py
git -C "$repo" show "$1:provenance/results/g434_negative12_1755425/negatives.txt" > original.txt
py=/home/kjhan/miniconda3/bin/python
git -C "$repo" show "$1:provenance/tools/g434_site_audit.py" > sitecheck.py
git -C "$repo" show "$1:provenance/results/g434_trace_audit_1759093/cells.csv" > targets.csv
echo 'a42ed553b18ee0c5dd0151bb860943670b092bb4320748477d178838ad4fcbd0  targets.csv' | sha256sum -c --status
if [[ "$2" == test ]];then
    "$py" -EB audit.py > tests.txt
    "$py" -EB sitecheck.py >> tests.txt
    sha256sum job.sbatch revision.txt audit.py sitecheck.py targets.csv original.txt tests.txt > artifacts.sha256
    echo SYNTHETIC_ONLY > COMPLETE
    exit 0
fi
test "$2" = 1759124
grep -Fxq "job=$2" "$p/revision.txt"
grep -Fxq 'runner=6a3f425500540c3d2f089f4cbe02f6e6095d2fbf' "$p/revision.txt"
grep -Fxq DIAGNOSTIC_ONLY "$p/TRACE_SAVED"
(cd "$p/zoom"; sha256sum -c --status inputs.sha256; sha256sum -c --status raw.sha256)
cp "$p/zoom/raw.sha256" parent.sha256
grep -Fxq REJECTED "$p/PHYSICS_FAILED"
(cd "$p/zoom"; sha256sum -c --status fields.sha256)
"$py" -EB audit.py "$p/zoom" > tests.txt
"$py" -EB sitecheck.py "$p/zoom" >> tests.txt
(cd "$p/zoom"; sha256sum -c --status "$root/parent.sha256")
sha256sum job.sbatch revision.txt audit.py original.txt tests.txt parent.sha256 cells.csv summary.json sitecheck.py targets.csv flux.csv flux.json > artifacts.sha256
echo DIAGNOSTIC_ONLY > COMPLETE
