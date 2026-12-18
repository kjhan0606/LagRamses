#!/bin/bash
#SBATCH --job-name=rar-p2-footprints
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_footprints_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_footprints_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_candidate_footprint.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
out=$base/analysis/rar_p2_candidate_footprint_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/rar_p2_candidate_footprint.py" > analysis.py
(cd "$base/analysis/rar_p2_skymapper_images_1778922" && sha256sum --strict --status -c artifacts.sha256)
printf '%s\n' 'Two already acquired moment-zero maps and r-band images only; no spectra, velocity maps or snapshots.' > output_policy.txt
sha256sum job.sbatch revision.txt analysis.py output_policy.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -IsB analysis.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 overlap.json candidate_footprints.pdf candidate_footprints.png > artifacts.sha256
echo RAR_P2_MOM0_FOOTPRINT_SCREEN_COMPLETE > COMPLETE
