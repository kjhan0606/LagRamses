#!/bin/bash
#SBATCH --job-name=rar-g434-fmass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_fresh_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_fresh_mass_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_fresh_mass.sbatch")
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
case "$2" in
1755026)
    raw=$base/runs/g434_fresh_from_1755026
    test -f "$raw/FAILED"
    git -C "$repo" show "$rev:provenance/results/g434_fresh_1755055/logs.sha256" | sha256sum -c --status
    (cd "$raw"; echo "aa4b1a0d67835e816725ad23fef8cb36e9ef77cb96278d41c7cd90761c958166  inputs.sha256"|sha256sum -c --status)
    ;;
1755081)
    raw=$base/runs/g434_fresh_from_1755081
    (cd "$raw";grep -Fxq G434_FRESH_COMPLETE COMPLETE;grep -Fxq job=1755132 revisions.txt;sha256sum -c --status artifacts.sha256)
    ;;
*) exit 2;;
esac
(cd "$raw";sha256sum -c --status inputs.sha256)
root=$base/analysis/g434_fresh_mass_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
sha256sum "$raw"/{inputs.sha256,quiet/run.log,ledger/run.log} > parents.sha256
git -C "$repo" archive "$rev" tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py |tar -x
git -C "$repo" show "$rev:provenance/tools/g434_fresh_mass.py" > tests/audit.py
OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -EB tests/audit.py "$raw" > summary.json
sha256sum -c --status parents.sha256
sha256sum job.sbatch revision.txt summary.json parents.sha256 > results.sha256
echo G434_FRESH_MASS_COMPLETE > COMPLETE
