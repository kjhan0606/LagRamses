#!/bin/bash
#SBATCH --job-name=rar-g434-pair-velocity
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_matched_velocity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_matched_velocity_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
pair=$2
[[ "$pair" =~ ^[0-9]+$ ]]
prior=$base/analysis/g434_matched_late_pair_$pair
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_matched_velocity.sbatch")
(
    cd "$prior"
    grep -Eq '^G434_LATE_COMMON_EPOCH_(PAIR|AND_JEANS)_VERIFIED$' COMPLETE
    sha256sum --strict --status -c artifacts.sha256 inputs.sha256
)
lcdm=$(awk '$2~/lcdm_g434_qumond_epoch_.*\/artifacts.sha256$/ {sub(/\/artifacts.sha256$/,"",$2); print $2}' "$prior/inputs.sha256")
info=$(awk '$2~/qumond_g434_sources_.*\/info_[0-9]+.txt$/ {print $2}' "$prior/inputs.sha256")
qsnap=$(dirname "$info")/data_$(basename "$info" .txt | cut -d_ -f2).h5
lsnap=$lcdm/zoom/output_00001/data_00001.h5
test -s "$qsnap"
test -s "$lsnap"
lcdm_ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008
qumond_ic=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008
out=$base/analysis/g434_matched_velocity_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Read existing matched snapshots only. No simulation outputs or backups.' \
    "free_bytes=$(df -B1 --output=avail "$base/analysis" | tail -1)" > output_policy.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_matched_velocity,g434_initial_velocity,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt provenance/tools/*.py "$prior/artifacts.sha256" \
    "$lcdm_ic"/ic_velb? "$qumond_ic"/ic_velb? "$lsnap" "$qsnap" > inputs.sha256
target=$(awk '$1=="aexp" && $2=="=" {print $3}' "$info")
env -u LD_LIBRARY_PATH -u PYTHONPATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_matched_velocity.py \
    "$lcdm_ic" "$qumond_ic" "$lsnap" "$qsnap" velocities.json --expected-aexp "$target"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 output_policy.txt velocities.json > artifacts.sha256
printf 'G434_MATCHED_VELOCITY_MODES_VERIFIED\n' > COMPLETE
