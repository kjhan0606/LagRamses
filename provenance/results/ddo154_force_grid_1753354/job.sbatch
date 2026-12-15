#!/bin/bash
#SBATCH --job-name=rar-ddo154-force-grid
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_force_grid_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_force_grid_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo154_reference_grid.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/ddo154_force_grid_${SLURM_JOB_ID:?}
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
git -C "$repo" show "$revision:provenance/results/ddo154_feature_uncertainty_20261203/summary.json" > inputs/uncertainty.json
git -C "$repo" show "$revision:provenance/results/ddo154_things_feature_20261203/summary.json" > inputs/things.json
git -C "$repo" show "$revision:provenance/results/ddo154_littlethings_inputs_20261202/cb1989_table6.csv" > inputs/angles.csv
for name in ddo154_reference_grid ddo154_radius_pair analyze_qumond_spherical_reference ngc2403_external_halo ngc2403_cpu512_radial_holdout ngc2403_fr02_periodic_boxes ngc2403_radial_contrast; do
    git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
done
options=()
extra=()
if [[ $# == 2 && ( $2 == --bends || $2 == --profiles ) ]]; then
    options=("$2")
    extra=(bends.json ring_fields.json)
    if [[ $2 == --profiles ]]; then
        extra+=(profile.json)
        cp /home/kjhan/BackUP/rar/data/littlethings/iorio2017/ddo154_onlinetab.txt inputs/iorio.txt
        for name in ddo154_pressure_bends ddo154_profile; do
            git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
        done
    fi
    for name in ddo154_bends ngc7793_bend_data ngc7793_outer_holdout ngc2403_bend_data ngc2403_frozen_bends ngc2403_gap_scan ngc2403_joint_shape rar_continuous_halo rar_shared_ring_box rar_zoom_equal_gbar rar_zoom_matched_rar rar_zoom_force_convergence; do
        git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
    done
else
    test "$#" -eq 1
fi
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
printf '%s\n' 'static reference only; no snapshots or backups; small tables; reserve 256 MiB' "free_bytes=$free" > output_policy.txt
sha256sum inputs/* *.py job.sbatch revision.txt output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl"
/home/kjhan/miniconda3/bin/python -B ddo154_reference_grid.py "${options[@]}" > analysis.log
/home/kjhan/miniconda3/bin/python -B ddo154_radius_pair.py
if [[ -f profile.json ]]; then
    echo 'dcb9fed3b4a9396fb563f26d84f2287d4fde4f4fbad2fbf50b698e89f1f9b29f  bends.json' | sha256sum -c -
fi
sha256sum -c --status inputs.sha256
sha256sum fields.json gaps.csv changes.csv radius_pairs.json "${extra[@]}" analysis.log > results.sha256
printf 'DDO154_REFERENCE_GRID_COMPLETE\n' > COMPLETE
