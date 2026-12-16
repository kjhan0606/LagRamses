#!/bin/bash
#SBATCH --job-name=rar-g434-jeans-cost
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_refinement_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_refinement_budget_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the pinned revision}
case "${2:?Pass step24 or step72}" in
    step24) job=1764616; number=00003 ;;
    step72) job=1765622; number=00004 ;;
    *) exit 2 ;;
esac
tools=provenance/tools
cmp "$0" <(git -C "$repo" show "$rev:$tools/g434_refinement_budget.sbatch")
parent=$base/runs/qumond_g434_sources_$job
mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
snap=output_$number/data_$number.h5
(cd "$parent"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
 grep -Eq "^[a-f0-9]{64}  $snap$" checkpoint.sha256
 sha256sum --strict --status -c checkpoint.sha256)
out=$base/analysis/g434_refinement_budget_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" -- "$tools"/{g434_refinement_budget,g434_jeans_snapshot,g434_matched_thermal,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" > inputs.sha256
sha256sum revision.txt job.sbatch "$parent/checkpoint.sha256" "$parent/output_$number/info_$number.txt" "$tools/"*.py >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tools/g434_refinement_budget.py" \
    "$parent/$snap" "$mask" budget.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 budget.json > artifacts.sha256
printf 'G434_REFINEMENT_BUDGET_COMPLETE\n' > COMPLETE
