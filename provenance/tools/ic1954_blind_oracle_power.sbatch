#!/bin/bash
#SBATCH --job-name=rar-ic1954-oracle
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_blind_oracle_power_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_blind_oracle_power_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass full committed revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_blind_oracle_power.sbatch")
out=$base/analysis/ic1954_blind_oracle_power_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ic1954_blind_oracle_power.py" > analyze.py
git -C "$repo" show "$rev:provenance/results/ic1954_continuous_overlap_1766735/overlap.json" > overlap.json
printf '%s\n' 'Read frozen photometric force predictions only. No observed velocities or error bars; no simulation snapshots or backups.' > output_policy.txt
sha256sum job.sbatch revision.txt analyze.py overlap.json output_policy.txt > inputs.sha256
/home/kjhan/miniconda3/bin/python -sB analyze.py overlap.json > forecast.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 forecast.json > artifacts.sha256
printf '%s\n' 'IC1954_BLIND_ORACLE_POWER_RECORDED' > COMPLETE
