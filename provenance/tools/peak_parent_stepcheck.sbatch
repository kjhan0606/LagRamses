#!/bin/bash
#SBATCH --job-name=rar-dt100
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_stepcheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_stepcheck_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
mode=${2:?mode}
count=${3:-310}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_stepcheck.sbatch")
out=$base/analysis/peak_parent_stepcheck_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode, $count common full steps, existing inputs only, no snapshots or backups" > output_policy.txt
runs=(oldq:qepoch_1772914 oldn:nepoch_1773038)
if [[ $mode == both ]]; then
    runs+=(halfq:qepoch_1773594 halfn:nepoch_1773595)
else
    test "$mode" = old
fi
for pair in "${runs[@]}"; do
    key=${pair%:*}
    dir=$base/runs/peak_parent_${pair#*:}
    (cd "$dir"; sha256sum --strict --status -c inputs.sha256)
    # Read exactly the original byte count, even if the log keeps growing.
    size=$(stat -c %s "$dir/rank_0.log")
    head -c "$size" "$dir/rank_0.log" > "$key.log"
    test "$(stat -c %s "$key.log")" = "$size"
    cp "$dir/inputs.sha256" "$key.inputs"
    if [[ $key == oldq ]]; then
        grep -Fq 'nonpositive raw evolving gas internal energy' "$dir/rank_12.log"
        grep -A5 'godunov+sync lev= 8 eint_min= -5.233E-14' "$dir/rank_12.log" > failure.txt
    fi
done
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_stepcheck,peak_parent_gravity,peak_parent_pair,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum revision.txt job.sbatch output_policy.txt *.log *.inputs failure.txt provenance/tools/*.py tests/*.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_parent_stepcheck.py "$mode" "$count" > summary.json
sha256sum -c --strict --status inputs.sha256
sha256sum summary.json matched.tsv inputs.sha256 revision.txt job.sbatch failure.txt output_policy.txt > artifacts.sha256
echo MATCHED_PREFIX_VERIFIED > COMPLETE
