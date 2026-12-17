#!/bin/bash
#SBATCH --job-name=rar-halo-cone
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_cone_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_cone_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full source revision}
runner=provenance/tools/rar_halo_cone.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
input=provenance/results/rar_direction_1760527/rays/sampled.npz
out=$base/analysis/rar_halo_cone_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/rar_halo_cone.py "$input" | tar xf -
grep -Fxq '194abc68bf3c4eef7f9accd519c4b4a3e88cc8ebfaa6d7904ad417ba9bf9e69b  sampled.npz' <(git -C "$repo" show "$rev:provenance/results/rar_direction_1760527/rays/artifacts.sha256")
printf '%s  %s\n' 194abc68bf3c4eef7f9accd519c4b4a3e88cc8ebfaa6d7904ad417ba9bf9e69b "$input" | sha256sum -c --status
printf '%s\n' 'Read-only analytic cone bounds using the existing 512-grid NGC 2403 sampled antipodal force pairs at two previously selected radii. No new observational kinematic data, simulation snapshots or backups.' > output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/rar_halo_cone.py "$input" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB provenance/tools/rar_halo_cone.py "$input" | tee report.txt
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 summary.json cone_bounds.csv report.txt > artifacts.sha256
echo RAR_ORIENTATION_CONE_CHECKED > COMPLETE
