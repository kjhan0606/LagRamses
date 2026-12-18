#!/bin/bash
#SBATCH --job-name=rar-g434-energy
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_precool_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_precool_gate_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
parent=${2:?parent job ID}
[[ $parent == 1778717 ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_precool_gate.sbatch")
src=$base/runs/lcdm_g434_fullphysics_fresh_$parent
out=$base/analysis/g434_precool_gate_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$src" > parent.txt
grep -Fxq LCDM_G434_FULLPHYSICS_FRESH_Z49_VERIFIED "$src/COMPLETE"
grep -E '  (run\.log|verification\.json|tree_summary\.json)$' "$src/artifacts.sha256" > parent.sha256
test "$(wc -l < parent.sha256)" -eq 3
(cd "$src"; sha256sum --strict --status -c "$out/parent.sha256")
grep -aFq 'godunov+sync' "$src/ramses_final3d"
grep -Fq 'Run completed' "$src/run.log"
if grep -Fq 'godunov+sync lev=' "$src/run.log"; then
    printf '%s\n' 'Recorded negative internal energy before cooling. Parent result is not admitted.' > report.txt
    sha256sum job.sbatch revision.txt parent.txt parent.sha256 report.txt > artifacts.sha256
    exit 1
fi
printf '%s\n' 'No recorded Godunov/synchronization negative internal-energy alerts in the combined MPI log.' \
    'Absence of alerts does not prove positivity at uninstrumented stages.' > report.txt
sha256sum job.sbatch revision.txt parent.txt parent.sha256 report.txt > artifacts.sha256
printf '%s\n' NO_RECORDED_PRECOOLING_NEGATIVE > COMPLETE
