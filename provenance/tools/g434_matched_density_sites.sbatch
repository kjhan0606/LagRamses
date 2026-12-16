#!/bin/bash
#SBATCH --job-name=rar-g434-density-sites
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_matched_density_sites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_matched_density_sites_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
pair=$2
mode=${3:-comparison}
[[ "$pair" =~ ^[0-9]+$ ]]
case "$mode" in
    comparison|fixed-ic)
        analysis=g434_matched_density_sites
        product=sites.json
        marker=G434_MATCHED_DENSITY_SITES_VERIFIED
        ;;
    inflow|inflow-fixed-ic)
        analysis=g434_matched_inflow
        product=inflow.json
        marker=G434_MATCHED_INFLOW_VERIFIED
        ;;
    jeans-sampling)
        analysis=g434_jeans_snapshot
        product=jeans.json
        marker=G434_JEANS_SAMPLING_VERIFIED
        ;;
    *) exit 2 ;;
esac
prior=$base/analysis/g434_matched_late_pair_$pair
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_matched_density_sites.sbatch")
(
    cd "$prior"
    grep -Eq '^G434_LATE_COMMON_EPOCH_(PAIR|AND_JEANS)_VERIFIED$' COMPLETE
    sha256sum --strict --status -c artifacts.sha256 inputs.sha256
)
lcdm=$(awk '$2~/lcdm_g434_qumond_epoch_.*\/artifacts.sha256$/ {sub(/\/artifacts.sha256$/,"",$2); print $2}' "$prior/inputs.sha256")
info=$(awk '$2~/qumond_g434_sources_.*\/info_[0-9]+.txt$/ {print $2}' "$prior/inputs.sha256")
qsnap=$(dirname "$info")/data_$(basename "$info" .txt | cut -d_ -f2).h5
lsnap=$lcdm/zoom/output_00001/data_00001.h5
lcdm_ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008
qumond_ic=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008
extra=()
extra_input=()
if [[ "$mode" == *fixed-ic ]]; then
    control_job=$4
    [[ "$control_job" =~ ^[0-9]+$ ]]
    control=$base/runs/qumond_g434_sources_$control_job
    (cd "$control" && grep -Fxq G434_NEWTON_GRAVITY_CONTROL_VERIFIED COMPLETE &&
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 checkpoint.sha256)
    checkpoint=$(awk '$2 ~ /^output_[0-9]+\/data_[0-9]+[.]h5$/ {print $2}' "$control/checkpoint.sha256")
    [[ "$checkpoint" =~ ^output_[0-9]+/data_[0-9]+[.]h5$ ]]
    extra=(--newton "$control/$checkpoint")
    extra_input=("$control/checkpoint.sha256" "$control/effective.nml")
fi
out=$base/analysis/"$analysis"_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Read existing matched density snapshots. No new simulation dumps or backups.' > output_policy.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_matched_density_sites,g434_jeans_snapshot,g434_matched_inflow,g434_matched_velocity,g434_initial_velocity,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
if [[ "$analysis" == g434_matched_inflow || "$analysis" == g434_jeans_snapshot ]]; then
    standard=$lcdm_ic/ic_refmap
    modified=$qumond_ic/ic_refmap
    extra_input+=("$standard" "$modified")
else
    standard=$lcdm_ic
    modified=$qumond_ic
fi
sha256sum job.sbatch revision.txt provenance/tools/*.py "$prior/artifacts.sha256" \
    "$lcdm_ic"/ic_deltab "$qumond_ic"/ic_deltab "$lsnap" "$qsnap" "${extra_input[@]}" > inputs.sha256
if [[ "$analysis" == g434_jeans_snapshot ]]; then
    target=$product
    stdout=/dev/null
else
    stdout=$product
    target=$(awk '$1=="aexp" && $2=="=" {print $3}' "$info")
fi
env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python -sB provenance/tools/"$analysis".py \
    "$standard" "$modified" "$lsnap" "$qsnap" "$target" "${extra[@]}" > "$stdout"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 output_policy.txt "$product" > artifacts.sha256
printf '%s\n' "$marker" > COMPLETE
