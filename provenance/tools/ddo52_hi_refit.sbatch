#!/bin/bash
#SBATCH --job-name=rar-ddo52-hi-refit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_hi_refit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_hi_refit_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
exe=$project/build/bbarolo_1.8.lMfpu4/BBarolo
cube=$project/data/littlethings/ddo52/DDO52_NA_ICL001.FITS
published=$project/data/littlethings/iorio2017/finalrot.zip
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_hi_refit.sbatch")
mode=${2:-regularized}
options=()
rings=(products/fit/rings_final1.txt)
case "$mode" in
    fixed) options+=(--fixed-geometry) ;;
    regularized) rings+=(products/fit/rings_final2.txt) ;;
    *) exit 2 ;;
esac
root=$base/analysis/ddo52_hi_refit_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$revision" > revision.txt
printf '%s  %s\n' \
    ff538ae1ce2ab85d0adb31ac38ea60c485462300de6e073e1c31af53ee32f4d9 "$cube" \
    d4c456c65801f65742a6c5b2b377cbd7c05b30db1acca75523554d0b98ce2285 "$published" \
    22e898e765476fb31ad3cdc63d5efc6e030eee4a2d35124a48377a63e0a927d3 "$exe" > inputs.sha256
sha256sum --check inputs.sha256
git -C "$repo" archive "$revision" provenance/tools | tar -xf -
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
threads=${SLURM_CPUS_PER_TASK:?}
export OMP_NUM_THREADS=$threads
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ddo52_hi_refit.py)
srun --ntasks=1 "${python[@]}" prepare "$cube" products --threads "$threads" "${options[@]}"
printf '%s\n' "$root/products/natural.par" > effective_parameters.txt
srun --ntasks=1 "$exe" -p products/natural.par > barolo.log 2>&1
srun --ntasks=1 "${python[@]}" summarize products "$published" "${options[@]}"
sha256sum revision.txt inputs.sha256 effective_parameters.txt barolo.log \
    products/{natural.par,cube_input.json,comparison.json,comparison.csv} \
    "${rings[@]}" products/fit/densprof.txt > artifacts.sha256
sha256sum --check --status artifacts.sha256
printf 'DDO52_HI_REFIT_COMPLETE\n' > COMPLETE
