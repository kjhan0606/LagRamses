#!/bin/bash
#SBATCH --job-name=rar-ddo52-flow-compare
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_radial_flow_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_radial_flow_compare_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass full committed revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_radial_flow_compare.sbatch")
out=$base/analysis/ddo52_radial_flow_compare_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ddo52_radial_flow_compare.py" > analyze.py
git -C "$repo" show "$rev:provenance/results/ddo52_radial_flow_plan_20261217/README.md" > plan.md
printf '%s\n' 'Reads only existing mock recovery products. No observed velocity, new synthetic cubes, simulation snapshots or backups.' > output_policy.txt
dirs=("$base/analysis/ddo52_field_pair_1764782" "$base/analysis/ddo52_field_pair_1767165" "$base/analysis/ddo52_field_pair_1767166")
for dir in "${dirs[@]}"; do
 if [[ -f $dir/COMPLETE ]]; then
  (cd "$dir"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
  sha256sum "$dir"/{COMPLETE,recovery.json,sectors.json} >> input_products.sha256
 fi
done
sha256sum job.sbatch revision.txt analyze.py plan.md output_policy.txt input_products.sha256 > inputs.sha256
/home/kjhan/miniconda3/bin/python -sB analyze.py "${dirs[@]}" > comparison.json
sha256sum --strict --status -c inputs.sha256 input_products.sha256
sha256sum inputs.sha256 comparison.json > artifacts.sha256
printf '%s\n' 'DDO52_RADIAL_FLOW_EXPLORATORY_COMPARISON_RECORDED' > COMPLETE
