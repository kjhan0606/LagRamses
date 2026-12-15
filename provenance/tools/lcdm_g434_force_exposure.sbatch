#!/bin/bash
#SBATCH --job-name=rar-g434-force
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_force_%j.err
set -euo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
control=$base/runs/g434_start13_1751770
thermal=$base/runs/g434_cool13_1751862
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_force_exposure.sbatch")
grep -Fxq G434_STARTUP_COMPARE_COMPLETE "$control/COMPLETE"
grep -Fxq G434_ADAPTIVE_COOLING_COMPLETE "$thermal/COMPLETE"
dest=$base/analysis/g434_force_$SLURM_JOB_ID
mkdir "$dest"
cd "$dest"
cp "$0" job.sbatch
echo "$1" > revision.txt
for d in "$control" "$thermal"; do
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d/artifacts.sha256" >> inputs.sha256
done
for d in "$control/fixed" "$control/adaptive" "$thermal/adaptive"; do
    (cd "$d"; sha256sum -c --status inputs.sha256)
    cmp "$control/fixed/selected_inputs.sha256" "$d/selected_inputs.sha256"
    cmp "$control/fixed/trace_points.txt" "$d/trace_points.txt"
done
cmp "$control/ramses_final3d" "$thermal/ramses_final3d"
for name in force_exposure cic_audit metal_pair thermal_pair; do
    git -C "$repo" show "$1:provenance/tools/lcdm_g434_$name.py" > "lcdm_g434_$name.py"
done
python3 -EB lcdm_g434_force_exposure.py "$control" "$thermal" > comparison.json
sha256sum -c --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 comparison.json > artifacts.sha256
echo G434_FORCE_EXPOSURE_COMPLETE > COMPLETE
