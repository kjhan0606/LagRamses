#!/bin/bash
#SBATCH --job-name=rar-ddo52-field-pair
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_field_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_field_pair_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
exe=$project/build/bbarolo_1.8.lMfpu4/BBarolo
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_field_pair.sbatch")
seed=${2:?Pass the calibration noise seed}
models=(qumond nfw_plus_baryons local_vector)
extra=()
if (( $# == 7 )) && [[ $7 == --smooth-null ]]; then
    models+=(smooth_null)
    extra+=(--smooth-null)
elif (( $# != 6 )); then
    echo "Expected six arguments with optional --smooth-null" >&2
    exit 2
fi
template=$base/analysis/ddo52_hi_refit_1746289/products
root=$base/analysis/ddo52_field_pair_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$revision" > revision.txt
printf '%s  %s\n' \
    c986e1ecaff33ec290b9e020b5317809b6fbc5d3e0993f5a0de39ce9cbded8f7 "$template/natural_crop.fits" \
    ca125aec4303d9653bed3a3bdef17115f98deb864e218963a5a02e9082127fb9 "$template/natural.par" \
    5e6ba8ce43d50ec5607224577f9da1230ec4849c4000560f5066183828a1d86b "$template/cube_input.json" \
    22e898e765476fb31ad3cdc63d5efc6e030eee4a2d35124a48377a63e0a927d3 "$exe" > inputs.sha256
sha256sum --check inputs.sha256
archive=provenance/results/ddo52_outer_1746240/products
reference=provenance/results/ddo52_vector_1746290/curvature.csv
git -C "$repo" archive "$revision" provenance/tools "$archive" "$reference" | tar -xf -
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:?}
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B)
srun --ntasks=1 "${python[@]}" provenance/tools/ddo52_field_pair.py "$template" pair \
    --seed "$seed" --weighting "${3:?mass map}" --response "${4:?response fraction}" \
    --radial-kms "${5:?radial speed}" --cutoff "${6:?outer radius}" "${extra[@]}"
sha256sum "$reference" "$archive"/{profiles.csv,forces.npz} > injected.sha256
for model in "${models[@]}"; do
    sha256sum "pair/$model"/{cube_input.json,natural_crop.fits,natural.par} >> injected.sha256
done
for model in "${models[@]}"; do
    dir=pair/$model
    srun --ntasks=1 "$exe" -p "$dir/natural.par" > "$dir/barolo.log" 2>&1
done
sha256sum --check injected.sha256
srun --ntasks=1 "${python[@]}" provenance/tools/ddo52_field_recovery.py pair > recovery.json
srun --ntasks=1 "${python[@]}" provenance/tools/ddo52_sector_recovery.py pair > sectors.json
sha256sum revision.txt inputs.sha256 injected.sha256 recovery.json sectors.json > artifacts.sha256
for model in "${models[@]}"; do
    sha256sum "pair/$model"/{barolo.log,fit/rings_final1.txt,fit/mask.fits} >> artifacts.sha256
done
for profile in pair/*/fit/densprof.txt; do
    if test -f "$profile"; then sha256sum "$profile" >> artifacts.sha256; fi
done
sha256sum --check --status artifacts.sha256
printf 'DDO52_FIELD_PAIR_COMPLETE\n' > COMPLETE
