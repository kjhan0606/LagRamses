#!/bin/bash
#SBATCH --job-name=rar-g480-heat
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_heat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_heat_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_heat.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
root=$base/analysis/g480_heat_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
run=$base/runs/g480_thermal_1763124
clock=$base/analysis/g480_clock_1763137
grep -Fxq G480_CLOCK "$clock/COMPLETE"
grep -Fxq G480_THERMAL_COMPLETE "$run/COMPLETE"
(cd "$clock"; sha256sum -c --status artifacts.sha256 parents.sha256)
(cd "$run"; sha256sum -c --status inputs.sha256 artifacts.sha256)
ref=provenance/results/lcdm_g434_stellar_start_1752802/zoom/audit.json
git -C "$repo" archive "$rev" provenance/tools/g480_heat.py "$ref" | tar -xf -
grep -F "  $ref" "$clock/parents.sha256" | sha256sum -c --status
sha256sum "$clock/artifacts.sha256" "$run/artifacts.sha256" "$ref" > parents.sha256
srun --ntasks=1 /home/kjhan/miniconda3/bin/python -EB provenance/tools/g480_heat.py "$run" "$clock"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 ledger.csv > artifacts.sha256
echo G480_HEAT > COMPLETE
