#!/bin/bash
#SBATCH --job-name=rar-g434-lcdm-z49-fresh
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_z49_staged_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_z49_staged_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?committed revision}
stage_id=${2:?verified sync job}
[[ $stage_id == 1778681 ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_g434_z49_staged.sbatch")
stage=$base/analysis/g434_full_sync_$stage_id
(
    cd "$stage"
    grep -Fxq 'G434_SYNC_VERIFIED Z49' COMPLETE
    sha256sum --strict --status -c inputs.sha256 artifacts.sha256
)
free=$(df -B1 --output=avail "$base" | tail -1)
budget=68719476736
test "$free" -gt $((2*budget))
root=$base/runs/lcdm_g434_fullphysics_fresh_${SLURM_JOB_ID:?}
mkdir "$root"
cp "$stage/candidate.nml" "$root/effective.nml"
cmp "$stage/candidate.nml" "$root/effective.nml"
git -C "$repo" show "$rev:provenance/tools/lcdm_g434_fullphysics_fresh.sbatch" > "$root/runner.sbatch"
cmp "$stage/job.sbatch" "$root/runner.sbatch"
# Report the actual installed schedule before running; the runner additionally
# checks the complete physics contract and the measured QUMOND checkpoint.
awk '/^[[:space:]]*(noutput|aout|tout|foutput|fbackup|nstepmax)=/ {print}' "$root/effective.nml"
printf 'effective_namelist=%s\nmax_snapshot_bytes=%s\nfree_bytes=%s\n' "$root/effective.nml" "$budget" "$free"
bash "$root/runner.sbatch" "$rev" 1767663 z49 "$stage_id"
