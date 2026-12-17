#!/bin/bash
#SBATCH --job-name=rar-sink-boundary-read
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_boundary_read_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_boundary_read_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
source=$base/runs/g434_sink_boundary_audit_1766865
revision=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_sink_boundary_reanalysis.sbatch")
(cd "$source"; sha256sum --strict --status -c inputs.sha256)
for run in r1_old r1_new r8_old r8_new; do
 test "$(cat "$source/$run/srun.status")" = 0
 grep -Fq 'Sink IC loaded: added=2' "$source/$run/run.log"
 grep -Fq 'Run completed' "$source/$run/run.log"
 if grep -Eiq 'failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling' "$source/$run/run.log"; then exit 1; fi
done
test -z "$(find "$source" -type d \( -name 'output_*' -o -name 'backup_*' \))"
root=$base/runs/g434_sink_boundary_read_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
git -C "$repo" show "$revision:provenance/tools/g434_sink_boundary_analyze.py" > analyze.py
printf 'Reads existing periodic boundary fixture tables; no simulation, snapshots or backups.\n' > output_policy.txt
sha256sum "$source"/r*/sink_tree_audit_rank*.txt > source.sha256
sha256sum job.sbatch revision.txt analyze.py output_policy.txt source.sha256 > inputs.sha256
python3 -EB analyze.py "$source" > summary.json
sha256sum --strict --status -c source.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json > artifacts.sha256
printf '%s\n' SINK_TREE_BOUNDARY_REANALYSIS_VERIFIED_NOT_PRODUCTION > COMPLETE
