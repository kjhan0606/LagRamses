#!/bin/bash
#SBATCH --job-name=rar-sink-tree-read
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_tree_read_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_tree_read_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
source=$base/runs/g434_sink_tree_audit_1766855
revision=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_sink_tree_reanalysis.sbatch")
(cd "$source"; grep -Fxq SINK_TREE_SMALL_FIXTURE_AUDIT_VERIFIED_NOT_PRODUCTION COMPLETE; sha256sum --strict --status -c artifacts.sha256; sha256sum --strict --status -c inputs.sha256)
root=$base/runs/g434_sink_tree_read_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
git -C "$repo" show "$revision:provenance/tools/g434_sink_tree_audit.py" > analyze.py
printf 'Reads existing per-rank small-fixture particle tables; no simulation, snapshots or backups.\n' > output_policy.txt
sha256sum job.sbatch revision.txt analyze.py output_policy.txt > inputs.sha256
python3 -EB analyze.py "$source" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json > artifacts.sha256
printf '%s\n' SINK_TREE_REANALYSIS_VERIFIED_NOT_PRODUCTION > COMPLETE
