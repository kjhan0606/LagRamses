#!/bin/bash
#SBATCH --job-name=rar-ddo133-noise
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_sidebands_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_sidebands_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
maps=$project/data/littlethings/ddo133
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_sidebands_${SLURM_JOB_ID:?}
revision=${1:?Pass full revision}
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo133_sidebands.sbatch")
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 16777216
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$revision" > revision.txt
for f in ddo133_cubes.sha256 ddo133_sidebands.py ddo154_cube_noise.py;do
    git -C "$repo" show "$revision:provenance/tools/$f" > "$f"
done
git -C "$repo" show "$revision:provenance/results/ddo133_light_1753075/products/geometry.json" > geometry.json
sha256sum job.sbatch geometry.json revision.txt *.py ddo133_cubes.sha256 > inputs.sha256
(cd "$maps";sha256sum -c --status "$out/ddo133_cubes.sha256")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B ddo133_sidebands.py "$maps" > analysis.log
(cd "$maps";sha256sum -c --status "$out/ddo133_cubes.sha256")
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 noise.json cov.npz analysis.log > results.sha256
echo COMPLETE > COMPLETE
