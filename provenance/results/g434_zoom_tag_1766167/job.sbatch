#!/bin/bash
#SBATCH --job-name=rar-g434-zoom-tag
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_zoom_tag_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_zoom_tag_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
tools=provenance/tools
cmp "$0" <(git -C "$repo" show "$rev:$tools/g434_zoom_tag_budget.sbatch")
if [[ "${2:-step24}" == step24 ]]; then
    jobs=(1764313 1764616)
    numbers=(00002 00003)
elif [[ "$2" == step72 ]]; then
    jobs=(1764616 1765622)
    numbers=(00003 00004)
else
    exit 2
fi
out=$base/analysis/g434_zoom_tag_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" > inputs.sha256
paths=()
for i in 0 1; do
    run=$base/runs/qumond_g434_sources_${jobs[i]}
    number=${numbers[i]}
    snap=output_$number/data_$number.h5
    (cd "$run"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
     grep -Eq "^[a-f0-9]{64}  $snap$" checkpoint.sha256
     sha256sum --strict --status -c checkpoint.sha256
     awk '$2 ~ /^ic(8|9|10|11|12)\/ic_pvar_00013$/ {print}' inputs.sha256 | sha256sum --strict --status -c -)
    sha256sum "$run/checkpoint.sha256" "$run/inputs.sha256" >> inputs.sha256
    paths+=("$run/$snap")
done
git -C "$repo" archive "$rev" "$tools"/{g434_zoom_tag_budget,g434_matched_thermal,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt "$tools"/*.py >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tools/g434_zoom_tag_budget.py" "$mask" "${paths[@]}" > tag_budget.json
sha256sum inputs.sha256 tag_budget.json > artifacts.sha256
printf 'G434_ZOOM_TAG_BUDGET_VERIFIED\n' > COMPLETE
