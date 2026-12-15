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
[[ $# == 0 || ( $# == 1 && ( $1 == --rings || $1 == --directions || $1 == --matched ) ) ]]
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
refs=()
if [[ ${1:-} == --matched ]]; then
    git -C "$repo" show "$revision:provenance/tools/ddo154_beam_match.py" > ddo154_beam_match.py
fi
if [[ ${1:-} == --directions || ${1:-} == --matched ]]; then
    for name in ddo154_response ddo154_noise_direction ngc2403_external_halo ngc2403_cpu512_radial_holdout; do
        git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
    done
    git -C "$repo" show "$revision:provenance/results/ddo154_force_grid_1749741/profile.json" > profile.json
    git -C "$repo" show "$revision:provenance/results/ddo154_photometric_halo_20261203/summary.json" > halo.json
    echo "827c7c8264243893dd3c53dff34f2de9acf4291d8bd1e80cf2bb1aab13608885  profile.json" | sha256sum -c -
    echo "14fa53cb68a88edce0178e42f95b286caa01f67b67131ed71f7f8d7fc26cae98  halo.json" | sha256sum -c -
    export MPLCONFIGDIR="$out/mpl"
    cp "$maps/../iorio2017/ddo154_onlinetab.txt" iorio.txt
    echo "203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853  iorio.txt" | sha256sum -c -
    refs=(profile.json halo.json iorio.txt)
fi
printf '%s\n' "$@" > options.txt
sha256sum job.sbatch revision.txt options.txt *.py cubes.sha256 "${refs[@]}" > inputs.sha256
(cd "$maps" && sha256sum -c --status "$out/cubes.sha256")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B ddo154_cube_noise.py "$maps" "$@" > noise.json
(cd "$maps" && sha256sum -c --status "$out/cubes.sha256")
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 noise.json > results.sha256
sha256sum -c --status results.sha256
echo DDO154_NOISE_COMPLETE > COMPLETE
