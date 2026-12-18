#!/bin/bash
#SBATCH --job-name=rar-heat100
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_heat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_heat_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_heat.sbatch")
out=$base/analysis/peak_parent_heat_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Longest common prefix with printed thermal energies, existing inputs only, no snapshots or backups" > output_policy.txt
runs=(oldq:qepoch_1772914 oldn:nepoch_1773038)
runs+=(halfq:qepoch_1773594 halfn:nepoch_1773595)
: > diagnostics.txt
for pair in "${runs[@]}"; do
    key=${pair%:*}
    dir=$base/runs/peak_parent_${pair#*:}
    (cd "$dir"; sha256sum --strict --status -c inputs.sha256)
    # Read exactly the original byte count, even if the log keeps growing.
    size=$(stat -c %s "$dir/rank_0.log")
    head -c "$size" "$dir/rank_0.log" > "$key.log"
    test "$(stat -c %s "$key.log")" = "$size"
    cp "$dir/inputs.sha256" "$key.inputs"
    grep -HE 'eint_min=|nonpositive raw evolving gas internal energy|failed to converge|MPI_ABORT' "$dir"/rank_*.log >> diagnostics.txt || test "$?" = 1
    grep -E '  (ic8/|ssp/|ramses_final3d$)' "$key.inputs" | sort > "$key.identity"
    test -s "$key.identity"
    cmp oldq.identity "$key.identity"
    if [[ $key == oldq ]]; then
        grep -Fq 'nonpositive raw evolving gas internal energy' "$dir/rank_12.log"
        grep -A5 'godunov+sync lev= 8 eint_min= -5.233E-14' "$dir/rank_12.log" > failure.txt
    fi
done
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_heat,peak_parent_stepcheck,peak_parent_gravity,peak_parent_pair,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum revision.txt job.sbatch output_policy.txt *.log *.inputs *.identity diagnostics.txt failure.txt provenance/tools/*.py tests/*.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_parent_heat.py > heat.json
sha256sum -c --strict --status inputs.sha256
sha256sum heat.json heat.tsv diagnostics.txt summary.json matched.tsv inputs.sha256 revision.txt job.sbatch failure.txt output_policy.txt > artifacts.sha256
echo THERMAL_PREFIX_VERIFIED > COMPLETE
