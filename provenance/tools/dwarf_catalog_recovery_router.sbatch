#!/bin/bash
#SBATCH --job-name=rar-dwarf-catalog-recovery
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_catalog_recovery_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_catalog_recovery_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_catalog_recovery_router.sbatch")
resume=$base/runs/dwarf_z0_resume_1779513
original=$base/runs/dwarf_z0_resume_1774170
oldcat=$base/analysis/dwarf_catalog_1774171
(cd "$resume"; sha256sum --strict --status -c artifacts.sha256)
root=$base/analysis/dwarf_catalog_recovery_${SLURM_JOB_ID:?}
mkdir "$root"; cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
if test -f "$oldcat/COMPLETE" && grep -Fxq DWARF_CATALOG_512_VERIFIED "$oldcat/COMPLETE"; then
    (cd "$oldcat"; sha256sum --strict --status -c artifacts.sha256 products/grouping.sha256)
    printf '%s\n' 'The original fine catalogue already completed; no duplicate submitted.' > route.txt
    sha256sum job.sbatch revision.txt route.txt > artifacts.sha256
    echo DWARF_CATALOG_RECOVERY_NOT_NEEDED > COMPLETE
    exit 0
fi
oldstate=$(sacct -X -nP -j 1774171 -o JobIDRaw,State%40 | awk -F'|' '$1==1774171 {print $2}')
printf '%s\n' "$oldstate" > old_catalog_state.txt
if grep -Fxq DWARF_Z0_CONTINUATION_NOT_NEEDED "$resume/COMPLETE"; then
    grep -Fxq DWARF_Z0_RESUME_VERIFIED "$original/COMPLETE"
    test "$oldstate" = FAILED
    test -f "$oldcat/FAILED"
    parentid=1774170
    snap=$(cat "$original/final_snapshot_path.txt")
    # The older submitted script requires an absolute entry, while the
    # parent writes a relative entry. Require the diagnosed mismatch.
    if grep -Fq "  $snap" "$original/artifacts.sha256"; then
        echo 'Old catalogue failure is not the diagnosed path mismatch' >&2
        exit 1
    fi
    git -C "$repo" show "$rev:provenance/tools/dwarf_snapshot_manifest.py" > verify_snapshot.py
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB verify_snapshot.py "$original" "$snap" > snapshot_verification.json
elif grep -Fxq DWARF_Z0_RESUME_VERIFIED "$resume/COMPLETE"; then
    case "$oldstate" in CANCELLED|'CANCELLED by 0') ;; *) echo 'Old catalogue was not automatically cancelled' >&2; exit 1;; esac
    test "$(cat "$base/analysis/dwarf_timeout_checkpoint_1779176/parent_state.txt")" = TIMEOUT
    parentid=1779513
else
    echo 'No verified parent output' >&2
    exit 1
fi
# A durable lock prevents a retry from duplicating a partially submitted graph.
lock=$base/analysis/dwarf_catalog_recovery_lock_1779513
mkdir "$lock"
printf '%s\n' "$SLURM_JOB_ID" > "$lock/router_job.txt"
printf '%s\n' "parent_job=$parentid" "catalogue_revision=$rev" > route.txt
git -C "$repo" archive "$rev" provenance/tools/{dwarf_catalog,dwarf_trace_all,dwarf_overlap,dwarf_pair_check,dwarf_zoom_regions,dwarf_aperture,dwarf_zoom_screen}.sbatch | tar xf -
scripts=$root/provenance/tools
submit() {
    local label=$1; shift
    local id
    if ! id=$(sbatch --parsable --kill-on-invalid-dep=yes "$@"); then
        echo "Submission failed for $label" >&2
        return 1
    fi
    if [[ ! $id =~ ^[0-9]+$ ]]; then
        echo "Invalid job ID for $label: $id" >&2
        return 1
    fi
    printf '%s\t%s\n' "$label" "$id" >> "$root/submitted.tsv"
    printf '%s\n' "$id"
}
catid=$(submit catalog "$scripts/dwarf_catalog.sbatch" "$rev" 512 "$parentid")
trace=$(submit trace --dependency="afterok:$catid" "$scripts/dwarf_trace_all.sbatch" "$rev" 512 "$catid")
links=$(submit links --dependency="afterok:$catid" "$scripts/dwarf_overlap.sbatch" "$rev" cross "$catid")
pair=$(submit pair --dependency="afterok:$trace:$links" "$scripts/dwarf_pair_check.sbatch" "$rev" cross "$catid" "$trace" "$links")
region=$(submit regions --dependency="afterok:$trace" "$scripts/dwarf_zoom_regions.sbatch" "$rev" 512 "$trace")
aperture=$(submit aperture --dependency="afterok:$trace" "$scripts/dwarf_aperture.sbatch" "$rev" 512 "$catid" "$trace")
screen=$(submit screen --dependency="afterok:$pair:$region:$aperture" "$scripts/dwarf_zoom_screen.sbatch" "$rev" 512 "$catid" "$trace" "$pair" "$region" "$aperture")
sha256sum job.sbatch revision.txt old_catalog_state.txt route.txt submitted.tsv "$scripts"/*.sbatch > artifacts.sha256
echo DWARF_CATALOG_RECOVERY_SUBMITTED > COMPLETE
