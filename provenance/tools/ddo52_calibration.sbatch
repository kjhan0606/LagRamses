#!/bin/bash
#SBATCH --job-name=rar-ddo52-calibration
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_calibration_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_calibration_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
exe=$project/build/bbarolo_1.8.lMfpu4/BBarolo
published=$project/data/littlethings/iorio2017/finalrot.zip
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_calibration.sbatch")
seed=${2:?Pass the calibration noise seed}
scale=${3:?Pass the outer exponential scale in arcsec}
template=$base/analysis/ddo52_hi_refit_1746289/products
root=$base/analysis/ddo52_calibration_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$revision" > revision.txt
printf '%s  %s\n' \
    c986e1ecaff33ec290b9e020b5317809b6fbc5d3e0993f5a0de39ce9cbded8f7 "$template/natural_crop.fits" \
    ca125aec4303d9653bed3a3bdef17115f98deb864e218963a5a02e9082127fb9 "$template/natural.par" \
    5e6ba8ce43d50ec5607224577f9da1230ec4849c4000560f5066183828a1d86b "$template/cube_input.json" \
    d4c456c65801f65742a6c5b2b377cbd7c05b30db1acca75523554d0b98ce2285 "$published" \
    22e898e765476fb31ad3cdc63d5efc6e030eee4a2d35124a48377a63e0a927d3 "$exe" > inputs.sha256
sha256sum --check inputs.sha256
git -C "$repo" archive "$revision" provenance/tools | tar -xf -
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:?}
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B)
srun --ntasks=1 "${python[@]}" provenance/tools/ddo52_hi_calibration.py "$template" products "$published" \
    --seed "$seed" --scale "$scale"
srun --ntasks=1 "${python[@]}" provenance/tools/ddo52_mask_pair.py prepare products relaxed
sha256sum products/natural_crop.fits products/cube_input.json > injected.sha256
for dir in products relaxed; do
    printf '%s\n' "$root/$dir/natural.par" >> effective_parameters.txt
    srun --ntasks=1 "$exe" -p "$dir/natural.par" > "$dir/barolo.log" 2>&1
    sha256sum --check injected.sha256
    srun --ntasks=1 "${python[@]}" provenance/tools/ddo52_hi_refit.py summarize "$dir" "$published" --fixed-geometry published
    srun --ntasks=1 "${python[@]}" provenance/tools/ddo52_mask_support.py "$dir"
done
srun --ntasks=1 "${python[@]}" provenance/tools/ddo52_mask_pair.py compare products relaxed --archive "$published" > paired.json
sha256sum revision.txt inputs.sha256 effective_parameters.txt injected.sha256 paired.json \
    products/{cube_input.json,natural_crop.fits} \
    {products,relaxed}/{natural.par,barolo.log,comparison.json,comparison.csv,mask_support.csv} \
    {products,relaxed}/fit/{rings_final1.txt,densprof.txt,mask.fits} > artifacts.sha256
sha256sum --check --status artifacts.sha256
printf 'DDO52_CALIBRATION_COMPLETE\n' > COMPLETE
