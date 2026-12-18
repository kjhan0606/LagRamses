#!/bin/bash
#SBATCH --job-name=rar-g434-j
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_angular_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_angular_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_angular.sbatch")

out=$base/analysis/g434_angular_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008" l
ln -s "$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008" q
prior=$base/analysis/g434_initial_velocity_1764918
(cd "$prior";sha256sum -c --strict --status artifacts.sha256)
grep -F '  /gpfs/' "$prior/inputs.sha256" > inputs.sha256
test "$(wc -l < inputs.sha256)" = 10
cp "$prior/velocity.json" initial.json
i=0
for job in 1767729 1767891; do
    d=$base/analysis/g434_fullphysics_pair_$job
    (cd "$d";test -s COMPLETE;sha256sum -c --strict --status artifacts.sha256)
    cp "$d/thermal.json" thermal$i.json
    i=$((i+1))
done
args=()
for item in lcdm_g434_fullphysics_epoch_1767665:00001 lcdm_g434_fullphysics_fresh_1767882:00001 qumond_g434_sources_1765622:00004 qumond_g434_sources_1765639:00005;do
    d=$base/runs/${item%:*}
    num=${item#*:}
    file=output_$num/data_$num.h5
    manifest=artifacts.sha256
    if [[ $item == qumond* ]];then manifest=checkpoint.sha256;fi
    (cd "$d";test -s COMPLETE;grep -F "  $file" "$manifest" | sha256sum -c --strict --status -)
    sha256sum "$d/$manifest" >> inputs.sha256
    args+=("$d/$file")
done
git -C "$repo" archive "$rev" -- provenance/tools/{g434_angular,g434_initial_velocity,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt initial.json thermal?.json provenance/tools/*.py >> inputs.sha256
sha256sum -c --strict --status inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_angular.py "${args[@]}" > angular.json
sha256sum -c --strict --status inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch angular.json > artifacts.sha256
echo G434_ANGULAR_MEASURED > COMPLETE
