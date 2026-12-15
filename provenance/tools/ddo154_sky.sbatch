#!/bin/bash
#SBATCH --job-name=rar-ddo154-sky
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_sky_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_sky_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
maps=$project/data/littlethings/ddo154
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_sky_${SLURM_JOB_ID:?}
revision=${1:?Pass the full Git revision}
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"

shift
[[ $# == 0 || ( $# == 1 && ( $1 == --moments || $1 == --response || $1 == --channels || $1 == --angular ) ) ]]
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo154_sky.sbatch")
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 16777216
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$revision" > revision.txt
for name in ddo154_sky ddo154_hi_annuli; do
    git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
done
archive=provenance/results/ddo154_fixed_source_inputs_20261202
for file in hi_profile_code.dat source_contract.json; do
    git -C "$repo" show "$revision:$archive/$file" > "$file"
done
git -C "$repo" show "$revision:$archive/variants/thick_hi/source_contract.json" > thick.json
git -C "$repo" show "$revision:provenance/results/ddo154_littlethings_inputs_20261202/inputs.sha256" > maps.sha256
manifests=(maps.sha256)
if [[ $# == 1 ]]; then
    git -C "$repo" show "$revision:provenance/tools/ddo154_moments.py" > ddo154_moments.py
    git -C "$repo" show "$revision:provenance/results/ddo154_littlethings_inputs_20261202/kinematic_inputs.sha256" |
        grep -E '  (ddo154/|iorio2017/ddo154_onlinetab[.]txt$)' > kinematic.sha256
    test "$(wc -l < kinematic.sha256)" = 5
    manifests+=(kinematic.sha256)
fi
if [[ ${1:-} == --channels ]]; then
    git -C "$repo" show "$revision:provenance/tools/ddo154_channels.py" > ddo154_channels.py
    git -C "$repo" show "$revision:provenance/results/ddo154_aw605_cubes/headers.json" > headers.json
fi
if [[ ${1:-} == --angular ]]; then
    git -C "$repo" show "$revision:provenance/tools/ddo154_angular.py" > ddo154_angular.py
fi
if [[ ${1:-} == --angular || ${1:-} == --response || ${1:-} == --channels ]]; then
    for name in ddo154_response ddo154_projection_check ngc2403_external_halo ngc2403_cpu512_radial_holdout; do
        git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
    done
    git -C "$repo" show "$revision:provenance/results/ddo154_force_grid_1749741/profile.json" > profile.json
    git -C "$repo" show "$revision:provenance/results/ddo154_photometric_halo_20261203/summary.json" > halo.json
    echo "827c7c8264243893dd3c53dff34f2de9acf4291d8bd1e80cf2bb1aab13608885  profile.json" | sha256sum -c -
    echo "14fa53cb68a88edce0178e42f95b286caa01f67b67131ed71f7f8d7fc26cae98  halo.json" | sha256sum -c -
    export MPLCONFIGDIR="$out/mpl"
fi
printf '%s\n' "$@" > options.txt
verify_maps() {
    (cd "$maps" && sha256sum -c --status "$out/maps.sha256")
    if [[ -f kinematic.sha256 ]]; then
        (cd "$maps/.." && sha256sum -c --status "$out/kinematic.sha256")
    fi
}
verify_maps
sha256sum job.sbatch revision.txt options.txt *.py *.dat *.json "${manifests[@]}" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -B ddo154_sky.py "$maps" "$@"
verify_maps
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 sky.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO154_SKY_COMPLETE > COMPLETE
