#!/bin/bash
#SBATCH --job-name=rar-lowz-age-compare
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_lowz_age_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_lowz_age_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
source=$base/runs/g434_lowz_candidate_1766969
rev=${1:?Pass committed revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_lowz_age_compare.sbatch")
(cd "$source"; grep -Fxq LOWZ_SOURCE_POLICY_DIAGNOSTIC_NOT_PRODUCTION COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/runs/g434_lowz_age_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/g434_lowz_age_compare.py" > analyze.py
printf 'Reads previous first-cohort test logs, no new simulations or snapshots.\n' > output_policy.txt
sha256sum job.sbatch revision.txt analyze.py output_policy.txt "$source/artifacts.sha256" > inputs.sha256
python3 -EB analyze.py "$source" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json > artifacts.sha256
printf '%s\n' LOWZ_FIRST_COHORT_MATCH_NOT_PRODUCTION > COMPLETE
