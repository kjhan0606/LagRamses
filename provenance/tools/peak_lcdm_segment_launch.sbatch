#!/bin/bash
#SBATCH --job-name=rar-lcdm-matched
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=12:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_segment_launch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_segment_launch_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
level=${2:?13 or 14}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_lcdm_segment_launch.sbatch")
case $level in
  13) stage=$base/analysis/peak_cut13_sync_1778772; marker='CUT13_TARGET_VERIFIED 160'
      root=$base/runs/peak_cut13_lcdm_${SLURM_JOB_ID:?}; runner=peak_cut13_lcdm; syncid=1778772 ;;
  14) stage=$base/analysis/peak_zoom_sync_1778577; marker='LCDM_TARGET_VERIFIED 160'
      root=$base/runs/peak_zoom_lepoch_${SLURM_JOB_ID:?}; runner=peak_zoom_lepoch; syncid=1778577 ;;
  *) exit 2 ;;
esac
(cd "$stage"; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
test "$(df -B1 --output=avail "$base" | tail -1)" -gt $((64*1024**3))
mkdir "$root"
cd "$root"
printf '%s\n' "$rev" > revision.txt
cp "$stage/candidate.nml" effective.nml
git -C "$repo" show "$rev:provenance/tools/$runner.sbatch" > runner.sbatch
sha256sum revision.txt effective.nml > approved.sha256
printf '%s\n' "Prerequisite=$stage/COMPLETE" "Candidate=$stage/candidate.nml" \
  "Actual effective namelist=$root/effective.nml" "Runner=$runner segment $syncid" > launch_receipt.txt
# The runner verifies the whole candidate against the pinned baseline and
# checks all fields, output count, target epoch, logs, checksums and budgets.
exec bash "$root/runner.sbatch" "$rev" segment "$syncid"
