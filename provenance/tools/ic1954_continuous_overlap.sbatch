#!/bin/bash
#SBATCH --job-name=rar-ic1954-continuous
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_continuous_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_continuous_overlap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full analysis revision}
script=provenance/tools/ic1954_continuous_overlap
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
out=$analysis/ic1954_continuous_overlap_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
table=()
metadata=()
for job in 1765710 1765752; do
    prior=$analysis/ic1954_blind_$job
    (cd "$prior"; test -s COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    table+=("$prior/predictions/predictions.csv")
    metadata+=("$prior/predictions/report.json")
done
cmp "${metadata[0]}" "${metadata[1]}"
git -C "$repo" archive "$rev" provenance/tools/{ic1954_continuous_overlap,ic1954_blind_ring_separation,ddo52_fixed_field,ddo154_fixed_field,ddo154_hi_force,ddo154_prepare_fixed_source,analyze_qumond_source_diagnostic,analyze_qumond_spherical_reference,ngc2403_cpu512_radial_holdout,ngc2403_external_halo,ngc2403_radial_contrast}.py | tar -xf -
printf '%s\n' 'Read two frozen photometric prediction tables only. No observed velocities or simulation outputs.' > output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/*.py "${table[@]}" "${metadata[@]}" > inputs.sha256
env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl" \
    /home/kjhan/miniconda3/bin/python -sB "$script.py" "${table[@]}" --metadata "${metadata[0]}" > overlap.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 overlap.json > artifacts.sha256
printf 'IC1954_BLIND_CONTINUOUS_OVERLAP_VERIFIED\n' > COMPLETE
