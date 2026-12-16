#!/bin/bash
#SBATCH --job-name=rar-g434-compression-sources
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_compression_sources_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_compression_sources_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass full revision}
mode=${2:-z94}
tool=provenance/tools/g434_compression_sources
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
case "$mode" in
    z94) pair=1765213; control=1765503; output=00001 ;;
    z86) pair=1765635; control=1766352; output=00002 ;;
    *) exit 2 ;;
esac
prior=$base/analysis/g434_matched_late_pair_$pair
nroot=$base/runs/qumond_g434_sources_$control
(
    cd "$prior"
    grep -Eq '^G434_LATE_COMMON_EPOCH_(PAIR|AND_JEANS)_VERIFIED$' COMPLETE
    sha256sum --strict --status -c artifacts.sha256 inputs.sha256
)
(
    cd "$nroot"
    grep -Fxq G434_NEWTON_GRAVITY_CONTROL_VERIFIED COMPLETE
    sha256sum --strict --status -c checkpoint.sha256 artifacts.sha256
)
lcdm=$(awk '$2~/lcdm_g434_qumond_epoch_.*\/artifacts.sha256$/ {sub(/\/artifacts.sha256$/,"",$2); print $2}' "$prior/inputs.sha256")
qinfo=$(awk '$2~/qumond_g434_sources_.*\/info_[0-9]+.txt$/ {print $2}' "$prior/inputs.sha256")
qid=$(basename "$qinfo" .txt | cut -d_ -f2)
qsnap=$(dirname "$qinfo")/data_$qid.h5
lsnap=$lcdm/zoom/output_00001/data_00001.h5
(cd "$lcdm" && sha256sum --strict --status -c artifacts.sha256)
(cd "$(dirname "$(dirname "$qinfo")")" && sha256sum --strict --status -c checkpoint.sha256)
nsnap=$nroot/output_$output/data_$output.h5
lmask=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_refmap
qmask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
target=$(awk '$1=="aexp" && $2=="=" {print $3}' "$qinfo")
mkdir "$base/analysis/g434_compression_sources_$SLURM_JOB_ID"
cd "$base/analysis/g434_compression_sources_$SLURM_JOB_ID"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$mode" > epoch.txt
printf '%s\n' 'Read-only existing HDF5 snapshots. No simulation outputs or backups.' > output_policy.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_compression_sources,g434_matched_inflow,g434_matched_velocity,g434_initial_velocity,g434_matched_density,g434_matched_density_sites,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt epoch.txt output_policy.txt provenance/tools/*.py "$prior/artifacts.sha256" \
    "$prior/inputs.sha256" "$nroot/checkpoint.sha256" "$lmask" "$qmask" "$lsnap" "$qsnap" "$nsnap" \
    "$qinfo" "$(dirname "$lsnap")/info_00001.txt" "$(dirname "$nsnap")/info_$output.txt" > inputs.sha256
env -u LD_LIBRARY_PATH -u PYTHONPATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python -sB "$tool.py" "$lmask" "$qmask" "$lsnap" "$qsnap" "$nsnap" "$target" > compression.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 compression.json > artifacts.sha256
printf '%s\n' G434_COMPRESSION_SOURCES_VERIFIED > COMPLETE
