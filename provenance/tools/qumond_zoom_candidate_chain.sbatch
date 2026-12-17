#!/bin/bash
#SBATCH --job-name=rar-q-peak-chain
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_zoom_candidate_chain_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_zoom_candidate_chain_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
parent_id=${2:?verified later parent}
[[ $parent_id =~ ^[0-9]+$ ]]
script=provenance/tools/qumond_zoom_candidate_chain
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
parent=$base/runs/g434_qumond_parent_later_$parent_id
(cd "$parent"; grep -Fxq G434_PARENT_LATER_TARGET_VERIFIED COMPLETE
 grep '  summary.json$' artifacts.sha256 | sha256sum --strict --status -c -)
out=$base/analysis/qumond_zoom_candidate_chain_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" "$script.py" \
 provenance/results/g434_parent_peak_registration_1766875/registration.json \
 provenance/results/qumond_origin_z49_1767367/{origin_mask.json,summary.json,archive.sha256} | tar xf -
(cd provenance/results/qumond_origin_z49_1767367; grep -E '  (origin_mask.json|summary.json)$' archive.sha256 | sha256sum --strict --status -c -)
cp "$parent/summary.json" later_summary.json
sha256sum job.sbatch revision.txt "$script.py" provenance/results/g434_parent_peak_registration_1766875/registration.json \
 provenance/results/qumond_origin_z49_1767367/{origin_mask.json,summary.json} later_summary.json > inputs.sha256
printf '%s\n' 'Compact read-only registration analysis. No simulation, snapshots or backups.' > output_policy.txt
srun --ntasks=1 /home/kjhan/miniconda3/bin/python -sB "$script.py" \
 provenance/results/g434_parent_peak_registration_1766875/registration.json \
 provenance/results/qumond_origin_z49_1767367/summary.json \
 provenance/results/qumond_origin_z49_1767367/origin_mask.json later_summary.json summary.json
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 output_policy.txt summary.json > artifacts.sha256
printf '%s\n' QUMOND_ZOOM_CANDIDATE_CHAIN_RECORDED > COMPLETE
