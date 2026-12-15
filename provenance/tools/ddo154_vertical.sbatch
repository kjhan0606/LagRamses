#!/bin/bash
#SBATCH --job-name=rar-ddo154-vertical
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_vertical_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_vertical_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo154_vertical.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/ddo154_vertical_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
mkdir inputs
archive=provenance/results/ddo154_fixed_source_inputs_20261202
for name in star_profile_code.dat hi_profile_code.dat source_contract.json; do
    git -C "$repo" show "$revision:$archive/$name" > "inputs/$name"
done
git -C "$repo" show "$revision:$archive/variants/thick_hi/source_contract.json" > inputs/thick.json
git -C "$repo" show "$revision:provenance/results/ddo154_photometric_halo_20261203/summary.json" > inputs/halo.json
git -C "$repo" show "$revision:provenance/results/ddo154_force_grid_1749625/fields.json" > inputs/fields.json
cp /home/kjhan/BackUP/rar/data/littlethings/iorio2017/ddo154_onlinetab.txt inputs/iorio.txt
for name in ddo154_reference_grid ddo154_vertical analyze_qumond_spherical_reference ngc2403_external_halo ngc2403_cpu512_radial_holdout ngc2403_fr02_periodic_boxes ngc2403_radial_contrast; do
    git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
done
shift
if [[ $# == 1 && ( $1 == --joint-halo || $1 == --pressure-only || $1 == --column || $1 == --balance ) ]]; then
    if [[ $1 == --joint-halo ]]; then
        for name in rar_continuous_halo rar_shared_ring_box ngc2403_joint_shape rar_zoom_equal_gbar rar_zoom_matched_rar rar_zoom_force_convergence; do
            git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
        done
    fi
    if [[ $1 == --balance ]]; then
        git -C "$repo" show "$revision:provenance/tools/ddo154_balance.py" > ddo154_balance.py
        git -C "$repo" show "$revision:provenance/tools/ddo154_log_bends.py" > ddo154_log_bends.py
        git -C "$repo" show "$revision:provenance/tools/ddo154_observed_sphere.py" > ddo154_observed_sphere.py
    fi
    git -C "$repo" show "$revision:provenance/tools/ddo154_column.py" > ddo154_column.py
    git -C "$repo" show "$revision:provenance/tools/ddo154_mixture.py" > ddo154_mixture.py
    git -C "$repo" show "$revision:provenance/results/ddo154_force_grid_1749741/profile.json" > inputs/profile.json
else
    test "$#" -eq 0
fi
printf '%s\n' "$@" > inputs/options.txt
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
printf '%s\n' 'static reference only; no snapshots or backups; small tables; reserve 256 MiB' "free_bytes=$free" > output_policy.txt
sha256sum inputs/* *.py job.sbatch revision.txt output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl"
/home/kjhan/miniconda3/bin/python -B ddo154_vertical.py "$@"
sha256sum -c --status inputs.sha256
products=(vertical.json)
if [[ ${1:-} == --balance ]]; then
    products+=(observed_sphere.json)
fi
sha256sum "${products[@]}" > results.sha256
sha256sum -c --status results.sha256
printf 'DDO154_VERTICAL_COMPLETE\n' > COMPLETE
