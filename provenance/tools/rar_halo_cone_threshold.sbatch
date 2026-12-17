#!/bin/bash
#SBATCH --job-name=rar-cone-threshold
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_cone_threshold_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_cone_threshold_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_halo_cone_threshold.sbatch")
out=$base/analysis/rar_halo_cone_threshold_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
for source in rar_halo_cone_threshold rar_halo_cone; do git -C "$repo" show "$rev:provenance/tools/$source.py" > "$source.py"; done
donor=provenance/results/rar_halo_cone_heights_1768524
git -C "$repo" show "$rev:$donor/profiles.json" > profiles.json
git -C "$repo" show "$rev:$donor/summary.json" > height_summary.json
git -C "$repo" show "$rev:$donor/artifacts.sha256" | awk '$2=="profiles.json" || $2=="summary.json"' | sed 's/  summary.json$/  height_summary.json/' > source.sha256
test "$(wc -l < source.sha256)" = 2
sha256sum -c --status source.sha256
printf '%s\n' 'Use only previously archived prescribed-source profiles and signed cone margins. No new simulation output, kinematics, or backup.' > output_policy.txt
sha256sum *.py job.sbatch revision.txt profiles.json height_summary.json source.sha256 output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs rar_halo_cone_threshold.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 summary.json thresholds.csv halo_cone_threshold.pdf halo_cone_threshold.png report.txt > artifacts.sha256
echo RAR_HALO_CONE_THRESHOLDS_CHECKED > COMPLETE
