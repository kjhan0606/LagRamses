#!/bin/bash
#SBATCH --job-name=rar-ddo154-noise
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_noise_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_noise_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
maps=$project/data/littlethings/ddo154
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_noise_${SLURM_JOB_ID:?}
revision=${1:?Pass full revision}
shift
[[ $# == 0 || ( $# == 1 && $1 == --rings ) ]]
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo154_cube_noise.sbatch")
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 16777216
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$revision" > revision.txt
git -C "$repo" show "$revision:provenance/tools/ddo154_cube_noise.py" > ddo154_cube_noise.py
git -C "$repo" show "$revision:provenance/results/ddo154_aw605_cubes/inputs.sha256" > cubes.sha256
if [[ $# == 1 ]]; then
    for name in ddo154_ring_noise ddo154_hi_annuli; do
        git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
    done
fi
printf '%s\n' "$@" > options.txt
sha256sum job.sbatch revision.txt options.txt *.py cubes.sha256 > inputs.sha256
(cd "$maps" && sha256sum -c --status "$out/cubes.sha256")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B ddo154_cube_noise.py "$maps" "$@" > noise.json
(cd "$maps" && sha256sum -c --status "$out/cubes.sha256")
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 noise.json > results.sha256
sha256sum -c --status results.sha256
echo DDO154_NOISE_COMPLETE > COMPLETE
