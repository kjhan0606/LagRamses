#!/bin/bash
#SBATCH --job-name=rar-p2-sky17
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_sky17_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_sky17_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_sky17.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
out=$base/analysis/rar_p2_sky17_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/rar_p2_sky17.py" > analysis.py
module purge
for f in footprint.csv merged_audit.csv; do
    git -C "$repo" show "$rev:provenance/results/rar_p2_dr2h_optical_1769304/$f" > "$f"
done
printf '%s\n' 'Seventeen fixed candidate positions and one survey documentation control; optical image metadata only.' \
    'No target pixels, spectral cubes, velocities, simulation snapshots or backups are requested.' \
    "At most 2 MiB per response; free_bytes=$free." > output_policy.txt
sha256sum job.sbatch revision.txt analysis.py footprint.csv merged_audit.csv output_policy.txt > inputs.sha256
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -IsB analysis.py
sha256sum --strict --status -c inputs.sha256
shopt -s nullglob
products=(metadata_*.csv)
sha256sum inputs.sha256 inventory.json "${products[@]}" > artifacts.sha256
echo RAR_P2_SKYMAPPER_METADATA_CHECKED > COMPLETE
