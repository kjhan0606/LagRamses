#!/bin/bash
#SBATCH --job-name=rar-g434-census
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_census_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_census_%j.err
set -euo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
src=$base/runs/g434_start13_1751233
dest=$base/analysis/g434_census_$SLURM_JOB_ID
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_pair_report.sbatch")
cd "$src"
grep -Fxq G434_STARTUP_COMPARE_COMPLETE COMPLETE
sha256sum -c --status artifacts.sha256
cmp fixed/selected_inputs.sha256 adaptive/selected_inputs.sha256
mkdir "$dest"
cp COMPLETE artifacts.sha256 "$dest/"
for mode in fixed adaptive; do
  (cd "$mode"; sha256sum -c --status inputs.sha256)
  mkdir "$dest/$mode"
  cp "$mode/audit.json" "$dest/$mode/"
  gzip -nc "$mode/run.log" > "$dest/$mode/run.log.gz"
done
cd "$dest"
git -C "$repo" show "$1:provenance/tools/lcdm_g434_pair_report.py" > report.py
echo "$1" > report_revision.txt
python3 -IB report.py . > pair.json
sha256sum report_revision.txt pair.json artifacts.sha256 > report.sha256
echo G434_CENSUS_COMPLETE > REPORT_COMPLETE
