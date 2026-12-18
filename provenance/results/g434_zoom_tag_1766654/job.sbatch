#!/bin/bash
#SBATCH --job-name=rar-g434-late-tag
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
cmp "$0" <(git -C "$repo" show "$rev:$tools/g434_zoom_tag_late.sbatch")
[[ $# == 3 && "$2" =~ ^[1-9][0-9]*$ && "$3" =~ ^[1-9][0-9]*$ ]]
jobs=("$2" "$3")
out=$base/analysis/g434_zoom_tag_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Read two existing QUMOND checkpoints and the original refinement mask. Write no snapshots or backups.' > output_policy.txt
mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" > inputs.sha256
paths=()
for i in 0 1; do
    run=$base/runs/qumond_g434_sources_${jobs[i]}
    (cd "$run"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
     sha256sum --strict --status -c checkpoint.sha256
     awk '$2 ~ /^ic(8|9|10|11|12)\/ic_pvar_00013$/ {print}' inputs.sha256 > "$out/tag_input_$i.sha256"
     [[ $(wc -l < "$out/tag_input_$i.sha256") == 5 ]]
     sha256sum --strict --status -c "$out/tag_input_$i.sha256")
    snap=$(awk '$2 ~ /^output_[0-9]+\/data_[0-9]+[.]h5$/ {print $2}' "$run/checkpoint.sha256")
    [[ "$snap" =~ ^output_[0-9]{5}/data_[0-9]{5}[.]h5$ ]]
    sha256sum "$run/checkpoint.sha256" "$run/inputs.sha256" >> inputs.sha256
    paths+=("$run/$snap")
done
git -C "$repo" archive "$rev" "$tools"/{g434_zoom_tag_budget,g434_matched_thermal,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt output_policy.txt tag_input_*.sha256 "$tools"/*.py >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tools/g434_zoom_tag_budget.py" "$mask" "${paths[@]}" > tag_budget.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 output_policy.txt tag_budget.json > artifacts.sha256
printf 'G434_ZOOM_TAG_BUDGET_VERIFIED\n' > COMPLETE
