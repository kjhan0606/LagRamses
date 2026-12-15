#!/bin/bash
#SBATCH --job-name=rar-d13-press
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_pressline_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_pressline_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
maps=$project/data/littlethings/ddo133
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_pressline_${SLURM_JOB_ID:?}
revision=${1:?Pass full revision}
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo133_pressline.sbatch")
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 16777216
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$revision" > revision.txt
git -C "$repo" archive "$revision" provenance/tools | tar -xf -
cp provenance/tools/ddo133_cubes.sha256 .
git -C "$repo" show "$revision:provenance/results/ddo133_gradient_1754035/products/slopes.csv" > slopes.csv
src=/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_mass_1753409_1
grep -Fxq DDO133_MASS_COMPLETE "$src/COMPLETE"
cp "$src/products/planes.npz" .
echo "10ccf5ce4414226970170f47d76b904cfc44f2f59667e5c93105fd2d46fac6a9  planes.npz" | sha256sum -c -
git -C "$repo" show "$revision:provenance/results/ddo133_light_1753075/products/geometry.json" > geometry.json
git -C "$repo" show "$revision:provenance/results/ddo133_velocity_1753559/1/products/speeds.npz" > speeds.npz
echo "006f3e59aeb8a18f515e0155451fcf7388deb2b254ef84bee6edd3286a6ef29c  speeds.npz" | sha256sum -c -
git -C "$repo" show "$revision:provenance/results/ddo133_mode_forecast_1753959/products/modes.npz" > modes.npz
echo "faf5e8cce0f8fdb56736e1c4a71e347b6180e3de1fec4d0bdb3c89f03b0f982b  modes.npz" | sha256sum -c -
sha256sum modes.npz speeds.npz job.sbatch geometry.json revision.txt planes.npz slopes.csv provenance/tools/ddo133_pressline.py ddo133_cubes.sha256 > inputs.sha256
(cd "$maps";sha256sum -c --status "$out/ddo133_cubes.sha256")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ddo133_pressline.py "$maps" > analysis.log
(cd "$maps";sha256sum -c --status "$out/ddo133_cubes.sha256")
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 trials.npz scores.csv analysis.log > results.sha256
echo COMPLETE > COMPLETE
