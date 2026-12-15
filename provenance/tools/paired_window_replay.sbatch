#!/bin/bash
#SBATCH --job-name=rar-fft-preplay
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:06:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_window_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_window_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_window_replay.sbatch")
out=$base/analysis/paired_window_replay_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/results/paired_window_1761126 \
    provenance/results/paired_fft_1760827/{newtonian,qumond}/density.npz \
    provenance/results/paired_shell_1760240/replay/{endpoint.csv,extended_32.npz,extended_64.npz} | tar xf -
find provenance -type f -print0 |LC_ALL=C sort -z |xargs -0 sha256sum > inputs.sha256
export PYTHON=/home/kjhan/miniconda3/bin/python
bash provenance/results/paired_window_1761126/rebuild.sh trial |tee report.txt
grep -Fq "Matched three grids" report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch report.txt trial/{bands.csv,summary.json,response.csv,shells.csv,forecast.csv,gas_window.pdf} > artifacts.sha256
echo RAR_PAIRED_WINDOW_REPLAY_VERIFIED > COMPLETE
